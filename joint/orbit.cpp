// Shared retarded Kepler orbit and small dense likelihoods. Units: days, au, ppm and mas.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
namespace py=pybind11;
using Array=py::array_t<double,py::array::c_style|py::array::forcecast>;
using namespace std;
constexpr double PI=3.141592653589793, TWOPI=2*PI;
constexpr double GM=.00029591220819207774, AU=1731.4568368055554, C=173.14463267424034;
constexpr double R=.004650467260962157, LENS=.0018256252122985349, CAD=.02043359821692;
inline double sq(double x){return x*x;}
inline double clip(double x){return max(-1.,min(1.,x));}
inline double area(double z,double p){
    if(z>=1+p)return 0;
    if(z<=1-p)return p*p;
    double u=(z*z+1-p*p)/(2*z), v=(z-u)/p;
    return (acos(clip(u))+p*p*acos(clip(v))-z*sqrt(max(0.,1-u*u)))/PI;
}

// Disk-integrated quadratic limb darkening. Taylor expand well inside the limb.
// Integrate the two non-constant moments over the intercepted annuli near contact.
struct Light {
    double a,b,c;
    Light(double q1,double q2){
        double u=2*sqrt(q1)*q2, v=sqrt(q1)*(1-2*q2), d=1-u/3-v/6;
        a=(1-u-v)/d;b=(u+2*v)/d;c=-v/d;
    }
    double blocked(double z,double p) const {
        if(z>=1+p)return 0;
        double s=1-z*z;
        if(1-z>3.5*p || z<p){
            double m=sqrt(s)-(1+s)*p*p/(8*s*sqrt(s));
            return p*p*(a+b*m+c*(s-.5*p*p));
        }
        double l=z-p,h=min(1.,z+p),n=0,u=0,v=0;
        // Midpoints of a sine transformation remove both square-root endpoints.
        constexpr int N=12;
        for(int j=0;j<N;j++){
            double t=(j+.5)*PI/N;
            double r=.5*((l+h)+(h-l)*cos(t)), mu=sqrt(max(0.,1-r*r));
            double w=sin(t)*r*2*asin(sqrt(max(0.,(p*p-sq(r-z))/(4*r*z))));
            n+=w;u+=w*mu;v+=w*mu*mu;
        }
        return n>0?area(z,p)*(a+(b*u+c*v)/n):0.;
    }
};

struct State {double x,y,dx,dy,rv;};
struct Orbit {
    double p,t0,h,k,e,w,n,q,cs,sn,cf,sf,ci,si,a,B,r,m2,a1,M0,lag,rear;
    explicit Orbit(const double* v) {
        p=v[0];t0=v[1];h=v[2];k=v[3];m2=v[9];r=v[7]*R;
        n=TWOPI/p;e=hypot(h,k);w=atan2(k,h);q=sqrt(1-e*e);
        cs=cos(w);sn=sin(w);cf=cos(v[5]);sf=sin(v[5]);
        a=cbrt(GM*(v[6]+m2)/(n*n));B=m2/(v[6]+m2);a1=B*a;
        ci=v[4]*r*(1+k)/(a*q*q);si=sqrt(1-ci*ci);
        auto conj=[&](double d){
            double u=atan2(d*q*cs,e+d*sn);
            return u-e*sin(u);
        };
        M0=conj(1.);
        lag=nearest(0.);
        rear=nearest(fmod(conj(-1.)-M0+TWOPI,TWOPI)/n)-lag;
    }
    State state(double dt,double scale) const {
        double m=remainder(dt*n+M0,TWOPI);
        double f=scale*si*n/C, u=e-f*q*cs,v=f*sn;
        double E=m+e*sin(m);
        for(int i=0;i<6;i++){
            double s=sin(E),c=cos(E);
            double d=(E-u*s+v*c-m-v*e)/(1-u*c-v*s);
            E-=d;if(abs(d)<3e-14)break;
        }
        double s=sin(E),c=cos(E);
        double x=scale*((c-e)*cs-q*s*sn),y=scale*((c-e)*sn+q*s*cs);
        double d=scale*n/(1-e*c),dx=d*(-s*cs-q*c*sn),dy=d*(-s*sn+q*c*cs);
        double rate=1+si*dy/C;
        return {x,y,dx/rate,dy/rate,dy*si*AU};
    }
    State relative(double dt) const {
        auto x=state(dt,a1),y=state(dt,a1-a);
        return {x.x-y.x,x.y-y.y,x.dx-y.dx,x.dy-y.dy,0};
    }
    double nearest(double dt)const{
        for(int i=0;i<4;i++){
            auto d=relative(dt);
            double delta=(d.x*d.dx+ci*ci*d.y*d.dy)/(sq(d.dx)+sq(ci*d.dy));
            dt-=delta;if(abs(delta)<1.e-11)break;
        }
        return dt;
    }
    double rv(double t)const{return state(t-t0+lag,a1).rv;}
    double impact(State d)const{return hypot(d.x,ci*d.y)/r;}
    double speed(State d)const{return hypot(d.dx,ci*d.dy)/r;}
    double K()const{return AU*n*a1*si/q;}
    void photo(double dt,const double* v,const Light& l,double *out)const{
        double lens=0,shadow=0;
        // Evaluate the retarded orbit at mid-exposure, then drift at its apparent velocity.
        if(abs(dt)<2.55){
            auto d=relative(dt+lag);
            double p=v[22]/v[7];
            constexpr int N=7;
            constexpr double x[N]={-.9491079123427585,-.7415311855993944,-.4058451513773972,0,
                                   .4058451513773972,.7415311855993944,.9491079123427585};
            constexpr double g[N]={.0647424830844348,.1398526957446383,.1909150252525595,.2089795918367347,
                                   .1909150252525595,.1398526957446383,.0647424830844348};
            if(d.y>0 && impact(d)<1.5){
                for(int j=0;j<N;j++){
                    double shift=.5*CAD*x[j],y=d.y+shift*d.dy;
                    double z=hypot(d.x+shift*d.dx,ci*y)/r;
                    double re=sqrt(LENS*m2*si*y)/v[7];
                    lens+=2*g[j]*l.blocked(z,re);shadow-=g[j]*l.blocked(z,p);
                }
            }
        }
        double scale=1e6*v[14]/(1+v[23]);
        out[0]=lens*scale;out[1]=shadow*scale;
    }
};

// Gaussian integration in information form. Last K columns have N(0,1) priors.
template<int D,int K> struct Normal {
    static constexpr int N=D+K;
    double g[N][N]={},ld=0;
    void add(const double* r,double weight){
        for(int i=0;i<N;i++){
            double x=weight*r[i];
            for(int j=0;j<=i;j++)g[i][j]+=x*r[j];
        }
    }
    void finish(double* result){
        for(int i=N-1;i>=D;i--){
            double pivot=g[i][i]+1.;
            ld+=log(pivot);
            for(int j=0;j<i;j++){
                double z=g[i][j]/pivot;
                for(int k=0;k<=j;k++)g[j][k]-=g[i][k]*z;
            }
        }
        for(int i=0;i<D;i++)result[i]=-.5*(ld+g[i][i]);
    }
};

double primary(const Orbit& o,const double* v,const double* a,int m){
    Light l(v[12],v[13]);
    double white=exp(2*v[15]),red=exp(2*v[16]),rate=exp(-v[17]),ll=0;
    for(int j=0;j<m;){
        Normal<1,3> norm;
        int cycle=int(a[j*6+4]);
        double mu[4]={},var=red,prev=0.;
        for(int first=j;j<m && a[j*6+4]==cycle;j++){
            auto r=a+j*6;
            double components[2];o.photo(r[0]-o.t0-cycle*o.p,v,l,components);
            double h=components[0]+components[1],f=20000*(1+1e-6*h),x=r[3];
            double b[4]={r[1]-h,f,x*f,x*x*f};
            double phi=j==first?0.:exp(-rate*(r[0]-prev));prev=r[0];
            var=red+phi*phi*(var-red);
            double d=var+sq(r[2])+white,ratio=var/d;
            for(int i=0;i<4;i++){b[i]-=mu[i]*phi;mu[i]=mu[i]*phi+ratio*b[i];}
            var*=1-ratio;
            norm.add(b,1/d);norm.ld+=log(d);
        }
        double value[1];norm.finish(value);ll+=value[0];
    }
    return ll;
}

void astrom(const Orbit& o,const double* v,const double* a,int m,double *out){
    Normal<2,6> norm;
    double white=exp(2*v[18]),same=exp(2*v[19]),px=v[11],beta=v[24]/(1+v[24]);
    for(int j=0;j<m;){
        double start=a[j*9],id=a[j*9+8],sum[8]={},wt=0;
        auto p=o.state(start-o.t0+o.lag,o.a1),s=o.state(start-o.t0+o.lag,o.a1-o.a);
        for(;j<m && a[j*9+8]==id;j++){
            auto r=a+9*j;
            double dt=r[0]-start;
            double X=px*((1-beta)*(p.x+dt*p.dx)+beta*(s.x+dt*s.dx));
            double Y=px*((1-beta)*(p.y+dt*p.dy)+beta*(s.y+dt*s.dy));
            double a0=r[1]-px*r[7]-X*(r[3]*o.sf+r[4]*o.cf),b=Y*o.ci*(r[4]*o.sf-r[3]*o.cf);
            double x[8]={a0-b,a0+b,100*r[3],100*r[4],100*r[5]*r[3],100*r[5]*r[4],r[6],.02*r[7]};
            double var=sq(r[2])+white,w=1/var;
            norm.add(x,w);norm.ld+=log(var);
            wt+=w;
            for(int k=0;k<8;k++)sum[k]+=w*x[k];
        }
        norm.add(sum,-same/(1+same*wt));norm.ld+=log1p(same*wt);
    }
    norm.finish(out);
}

Array calc(Array pars,Array phot,Array al,Array rv,int threads){
    if(pars.shape(1)!=25||phot.shape(1)!=6||al.shape(1)!=9||rv.shape(1)!=5)throw py::value_error("invalid data dimensions");
    int m=pars.shape(0);
    Array result({m,18});
    auto R=result.mutable_data();
    auto v0=pars.data();auto f=phot.data();auto t=al.data();auto u=rv.data();
    int nf=phot.shape(0),na=al.shape(0),nr=rv.shape(0);
    {
        py::gil_scoped_release release;
        #pragma omp parallel for num_threads(threads) if(m>=16) schedule(static)
        for(int i=0;i<m;i++){
            auto v=v0+25*i;
            Orbit o(v);
            auto r=R+18*i;
            r[0]=primary(o,v,f,nf);
            astrom(o,v,t,na,r+1);
            r[3]=r[4]=0;
            for(int j=0;j<nr;j++){
                auto q=u+5*j;
                double d=sq(q[2])+exp(2*v[21]);
                double chi=sq(q[1]-v[20]-o.rv(q[0]))/d;
                r[3]-=.5*(chi+log(d));r[4]+=chi;
            }
            auto a=o.relative(o.lag),b=o.relative(o.rear+o.lag);
            r[5]=o.e;r[6]=o.w;r[7]=o.ci;r[8]=o.K();r[9]=o.a;r[10]=o.lag;
            r[11]=o.impact(a);r[12]=o.speed(a);r[13]=a.y*o.si;
            r[14]=o.rear;r[15]=o.impact(b);r[16]=o.speed(b);r[17]=-b.y*o.si;
        }
    }
    return result;
}

// Common prediction operator for the spectrum likelihood, diagnostics and forecasts.
Array predict(Array pars,Array time,int kind,int threads){
    if(pars.shape(1)!=25||time.ndim()!=1||kind<0||kind>2)throw py::value_error("invalid prediction request");
    int m=pars.shape(0),s=time.shape(0),n=kind==0?1:2;
    Array a({m,s,n});
    auto v=pars.data();auto t=time.data();auto r=a.mutable_data();
    {
        py::gil_scoped_release release;
        #pragma omp parallel for num_threads(threads) if(m>=16) schedule(static)
        for(int i=0;i<m;i++){
            Orbit o(v+25*i);
            auto q=v+25*i;
            Light l(q[12],q[13]);
            for(int j=0;j<s;j++){
                auto z=r+(i*s+j)*n;
                double dt=t[j]-o.t0;
                if(kind==0)z[0]=o.rv(t[j]);
                if(kind==1)o.photo(remainder(dt,o.p),q,l,z);
                if(kind==2){
                    double beta=q[24]/(1+q[24]);
                    auto p=o.state(dt+o.lag,o.a1),b=o.state(dt+o.lag,o.a1-o.a);
                    double X=q[11]*((1-beta)*p.x+beta*b.x),Y=q[11]*((1-beta)*p.y+beta*b.y)*o.ci;
                    z[0]=X*o.sf-Y*o.cf;z[1]=X*o.cf+Y*o.sf;
                }
            }
        }
    }
    return a;
}

PYBIND11_MODULE(_orbit,m){
    m.def("calc",&calc);
    m.def("predict",&predict);
}
