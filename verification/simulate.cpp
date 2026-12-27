/* Batch kernel for robustness.py. SI units except gap metrics (mm) and time (ms).
   No global mutable state. All randomness and control matrices come from Python. */
#include <algorithm>
#include <array>
#include <cmath>

namespace {
constexpr int N=500, P=12;
constexpr double h=0.001, bias=6., k=4.905e-5;
using State = std::array<double,3>;
using Plan = std::array<double,P>;
enum Mode { PID, OBSERVER, LQG, MPC, DELAYED, REPLAY };

double dot(const double* row, const State& x) {
    return row[0]*x[0]+row[1]*x[1]+row[2]*x[2];
}
State advance(const State& x, double a, const double* model) {
    State y;
    for(int j=0;j<3;j++) y[j]=dot(model+3*j,x)+model[9+j]*a;
    return y;
}

// Minimize 1/2 (z-free)' H (z-free) subject to lo <= z <= hi.
// Start at a feasible point. Minimize over the free variables, stop at the
// first bound, and release a bound if its multiplier has the wrong sign.
bool box(const double* H, const Plan& free, double lo, double hi, Plan& z,
         double& worst) {
    int active[P]{};
    bool interior=true;
    for(int i=0;i<P;i++) {
        z[i]=std::clamp(free[i],lo,hi);
        if(z[i]!=free[i]) {
            active[i]=(free[i]<lo ? -1 : 1);
            interior=false;
        }
    }
    if(interior) return true;
    for(int it=0;it<10*P;it++) {
        int ids[P], m=0;
        for(int i=0;i<P;i++) if(!active[i]) ids[m++]=i;
        double L[P][P];
        Plan step{};
        // Solve H_FF step_F = -gradient_F by Cholesky substitution.
        for(int i=0;i<m;i++) {
            int r=ids[i];
            for(int j=0;j<=i;j++) {
                double a=H[P*r+ids[j]];
                for(int l=0;l<j;l++) a-=L[i][l]*L[j][l];
                L[i][j]=(i==j ? std::sqrt(a) : a/L[j][j]);
            }
            double b=0;
            for(int j=0;j<P;j++) b-=H[P*r+j]*(z[j]-free[j]);
            for(int j=0;j<i;j++) b-=L[i][j]*step[ids[j]];
            step[r]=b/L[i][i];
        }
        double fraction=1.;
        int hit=-1;
        for(int i=m-1;i>=0;i--) {
            int r=ids[i];
            for(int j=i+1;j<m;j++) step[r]-=L[j][i]*step[ids[j]];
            step[r]/=L[i][i];
            double t=1.;
            if(z[r]+step[r]>hi) t=(hi-z[r])/step[r];
            if(z[r]+step[r]<lo) t=(lo-z[r])/step[r];
            if(t<fraction) { fraction=t; hit=r; }
        }
        for(int i=0;i<P;i++) z[i]=std::clamp(z[i]+fraction*step[i],lo,hi);
        if(hit>=0) {
            active[hit]=(step[hit]>0 ? 1 : -1);
            z[hit]=(active[hit]>0 ? hi : lo);
            continue;
        }
        int release=-1;
        double score=1e-10, residual=0;
        for(int i=0;i<P;i++) {
            double g=0;
            for(int j=0;j<P;j++) g+=H[P*i+j]*(z[j]-free[j]);
            if(!std::isfinite(g)) return false;
            residual=std::max(residual,std::abs(z[i]-std::clamp(z[i]-g,lo,hi)));
            if(active[i]*g>score) { score=active[i]*g; release=i; }
        }
        if(release<0) {
            worst=std::max(worst,residual);
            return residual<1e-7;
        }
        active[release]=0;
    }
    return false;
}

struct Plant {
    double R,L0,m;
    State rates(const State& x, double u) const {
        const double ratio=x[2]/x[0];
        return {x[1], 9.81-k*ratio*ratio/m,
                (u-R*x[2]+2*k*ratio*x[1]/x[0])/(L0+2*k/x[0])};
    }
    // One RK4 substep. Integrate the resistive loss with the same weights.
    void integrate(State& x, double u, double& loss, double dt) const {
        auto shifted=[&](State d, double a) {
            return State{x[0]+a*d[0],x[1]+a*d[1],x[2]+a*d[2]};
        };
        State a=rates(x,u), xb=shifted(a,dt/2), b=rates(xb,u),
              xc=shifted(b,dt/2), c=rates(xc,u), xd=shifted(c,dt), d=rates(xd,u);
        loss+=R*dt/6*(x[2]*x[2]+2*xb[2]*xb[2]+2*xc[2]*xc[2]+xd[2]*xd[2]);
        for(int j=0;j<3;j++) x[j]+=dt/6*(a[j]+2*b[j]+2*c[j]+d[j]);
    }
};

int release(int mode, const double* row, const double* model, const double* ctrl,
            int substeps, double* out, double* trace) {
    Plant plant{row[0],row[1],row[2]};
    const int delay=static_cast<int>(row[3]);
    const double limit=row[4], *noise=row+5;
    const double *gains=ctrl+3, *policy=gains+3*N, *H=policy+3*P;
    State x{.011,0.,1.}, prior{}, readings[N];
    double command[N], integral=0, derivative=0, previous=0;
    double sum=0, heat=0, worst=0, peak=1.;
    int start=0, bound=0, changed=0;
    for(int n=0;n<=N;n++) {
        const double err=1000*x[0]-10;
        sum+=err*err;
        if(std::abs(err)>.05) start=n+1;
        if(trace) for(int j=0;j<3;j++) trace[4*n+j]=x[j];
        if(n==N) break;
        readings[n]={x[0]-.01+noise[n],x[1],x[2]-1.};
        double u=bias;
        int j=n-delay;
        if(j>=0) {
            double p=readings[j][0];
            if(mode==PID) {
                if(j) derivative=.5*(derivative+(p-previous)/h);
                previous=p;
                double trial=integral+h*p;
                u+=ctrl[0]*p+ctrl[1]*derivative+ctrl[2]*trial;
                if(!((u>limit && p>0)||(u<0 && p<0))) integral=trial;
            } else {
                State estimate=readings[j];
                if(mode<=MPC) {
                    // Only the scalar p enters these observers.
                    for(int i=0;i<3;i++) estimate[i]=prior[i]+gains[3*j+i]*(p-prior[0]);
                    if(delay>0) prior=advance(estimate, command[j]-bias, model);
                }
                if(mode!=DELAYED)
                    for(int i=j;i<n;i++) estimate=advance(estimate,command[i]-bias,model);
                if(mode==MPC) {
                    Plan free,z;
                    for(int i=0;i<P;i++) free[i]=dot(policy+3*i,estimate);
                    if(!box(H,free,-bias,limit-bias,z,worst)) return -1;
                    if(std::abs(z[0]-std::clamp(free[0],-bias,limit-bias))>1e-7) changed++;
                    u+=z[0];
                } else u-=dot(ctrl,estimate);
                if(mode<=MPC && delay==0)
                    prior=advance(estimate,std::clamp(u,0.,limit)-bias,model);
            }
        }
        if(!std::isfinite(u)) return -2;
        command[n]=std::clamp(u,0.,limit);
        if(command[n]==0 || command[n]==limit) bound++;
        if(trace) trace[4*n+3]=command[n];
        for(int s=0;s<substeps;s++) {
            plant.integrate(x,command[n],heat,h/substeps);
            if(!std::isfinite(x[0]+x[1]+x[2]+heat)) return -3;
            peak=std::max(peak,std::abs(x[2]));
            if(x[0]<=.001 || x[0]>=.020) {
                out[0]=n+(s+1.)/substeps;
                out[1]=-1;
                out[2]=out[3]=out[4]=out[5]=NAN;
                out[6]=bound; out[7]=changed; out[8]=worst;
                return 0;
            }
        }
    }
    out[0]=0; out[1]=start<=450 ? start : -1;
    out[2]=std::sqrt(sum/(N+1)); out[3]=heat; out[4]=peak;
    out[5]=1000*x[0]-10; out[6]=bound; out[7]=changed; out[8]=worst;
    return 0;
}
} // namespace

extern "C" int batch(int mode, int count, const double* rows, const double* model,
                     const double* ctrl, int substeps, double* out, double* trace) {
    for(int i=0;i<count;i++) {
        int status=release(mode,rows+i*(5+N),model,ctrl,substeps,out+9*i,
                           trace ? trace+4*(N+1)*i : nullptr);
        if(status) return status;
    }
    return 0;
}
