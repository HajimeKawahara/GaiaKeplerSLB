// Additional factors evaluated on the same orbital samples as the pulse and CCD model.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <algorithm>
#include <cmath>
#include <vector>
namespace py=pybind11;
using namespace std;
using Array=py::array_t<double,py::array::c_style|py::array::forcecast>;
constexpr double PI=3.141592653589793, CAD=.02043359821692;

// Fraction of a uniform white dwarf hidden by the primary, with a 32-step exposure integral.
inline double eclipse(double dt,double b,double speed,double p){
    double x=max(0.,abs(dt)-CAD*.5)*speed;
    if(x*x+b*b>=(1+p)*(1+p))return 0;
    x=(abs(dt)+CAD*.5)*speed;
    if(x*x+b*b<=(1-p)*(1-p))return 1;
    double sum=0;
    for(int k=0;k<32;k++){
        double a=speed*(dt+CAD*((k+.5)/32-.5)),z=sqrt(a*a+b*b);
        if(z>=1+p)continue;
        if(z<=1-p){sum+=1;continue;}
        double u=(z*z+1-p*p)/(2*z),v=(z-u)/p;
        double area=acos(min(1.,u))+p*p*acos(max(-1.,min(1.,v)))-z*sqrt(max(0.,1-u*u));
        sum+=max(0.,min(1.,area/(PI*p*p)));
    }
    return sum/32.;
}

// Shared, fixed data vector. The null likelihood is common to all eclipse times.
// stats columns are -h' P y, h' P h, sampled signal duration and exposure count.
Array occult(Array pars,Array table,Array precision,int threads){
    if(pars.shape(1)!=4 || table.shape(1)!=6 || table.shape(0)!=precision.shape(0))
        throw py::value_error("invalid eclipse inputs");
    int m=pars.shape(0),n=table.shape(0),stride=precision.shape(1);
    Array out({m,4});
    auto p=pars.data();auto t=table.data();auto w=precision.data();auto y=out.mutable_data();
    {
        py::gil_scoped_release release;
        #pragma omp parallel num_threads(threads) if(m>=200)
        {
            vector<double> h(stride);
            #pragma omp for schedule(static)
            for(int j=0;j<m;j++){
                auto q=p+4*j,r=t;
                double center=q[0],b=q[1],v=q[2],k=q[3],a=0,d=0,coverage=0,points=0;
                double width=sqrt(max(0.,(1+k)*(1+k)-b*b))/v+.5*CAD;
                int i=0,end=n;
                while(i<end){
                    int mid=(i+end)/2;
                    if(t[mid*6]<center-width)i=mid+1;else end=mid;
                }
                while(i<n && t[6*i]<=center+width){
                    int first=i,off=int(t[6*i+3]);
                    int last=min(n,i+stride-off);
                    while(i<last && t[6*i]<=center+width && t[6*i+4]==t[6*first+4]){
                        r=t+6*i;
                        double value=eclipse(r[0]-center,b,v,k);
                        coverage+=value*CAD;
                        points+=value>0;
                        h[i-first]=value*r[2];
                        a-=h[i-first]*r[1];
                        i++;
                    }
                    for(int u=first;u<i;u++){
                        const double* z=w+stride*u+off;
                        double c=0.;
                        for(int l=0;l<u-first;l++)c+=h[l]*z[l];
                        d+=h[u-first]*(2*c+h[u-first]*z[u-first]);
                    }
                }
                y[4*j]=a;y[4*j+1]=d;y[4*j+2]=coverage;y[4*j+3]=points;
            }
        }
    }
    return out;
}

// Integrate over a common positive Ca line depth (uniform from zero to 1.2).
inline double depth(double a,double b){
    if(b<.00001)return 1.;
    double s=sqrt(b),z=a/s,u=1.2*s-z;
    double diff=z<0?erfc(-z/sqrt(2.))-erfc(u/sqrt(2.)):
        (u<0?erfc(-u/sqrt(2.))-erfc(z/sqrt(2.)):erf(u/sqrt(2.))+erf(z/sqrt(2.)));
    return exp(.5*z*z)*sqrt(PI*.5)*diff/(1.2*s);
}

// A shared systemic velocity and one interpolated quadratic log likelihood
// for each visit. If present the last velocity is the LAMOST prediction.
Array rvs(Array pred,Array ab,Array gamma,double obs,double err,int threads){
    int n=pred.shape(0),visits=ab.shape(1),width=ab.shape(2),ng=gamma.size(),stride=pred.shape(1);
    if(stride!=visits+(err>0)||ab.shape(0)!=2||width%2!=1||ng<2)
        throw py::value_error("invalid RVS inputs");
    auto vel=pred.data(),scores=ab.data(),grid=gamma.data();
    Array result({n,4});
    auto y=result.mutable_data();
    {
        py::gil_scoped_release release;
        #pragma omp parallel num_threads(threads) if(n>=128)
        {
            vector<double> a(ng),b(ng);
            #pragma omp for schedule(static)
            for(int i=0;i<n;i++){
                auto v=vel+stride*i;
                fill(a.begin(),a.end(),0.);fill(b.begin(),b.end(),0.);
                for(int k=0;k<visits;k++){
                    double start=v[k]+grid[0]+width/2;
                    int step=int(grid[1]-grid[0]),first=int(floor(start));
                    double frac=start-first;
                    if(first<0||first+(ng-1)*step+1>=width){a[0]=NAN;break;}
                    auto u=scores+k*width+first;
                    auto w=u+visits*width;
                    for(int j=0;j<ng;j++){
                        int m=j*step;
                        a[j]+=u[m]+frac*(u[m+1]-u[m]);
                        b[j]+=w[m]+frac*(w[m+1]-w[m]);
                    }
                }
                double total=0,g=0,g2=0,mean=0;
                for(int j=0;j<ng;j++){
                    double w=1;
                    if(err>0){
                        double z=(obs-grid[j]-v[visits])/err;
                        w=exp(-.5*z*z);
                    }
                    double mass=w*depth(a[j],b[j]);
                    mean+=w;total+=mass;g+=mass*grid[j];g2+=mass*grid[j]*grid[j];
                }
                y[4*i]=log(total/mean);y[4*i+1]=g/total;y[4*i+2]=g2/total;y[4*i+3]=log(mean/ng);
            }
        }
    }
    return result;
}
PYBIND11_MODULE(_weights,m){
    m.def("occult",&occult);
    m.def("rvs",&rvs);
}
