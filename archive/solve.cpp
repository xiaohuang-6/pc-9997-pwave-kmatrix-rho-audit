#include<bits/stdc++.h>
#include<omp.h>
using namespace std;using C=complex<double>;
struct Model{double m,d,g1,g2,c1,c2,x;int l;};
C momentum(C z){return sqrt(z);}
C det(Model p,C z,int s,int t){
 C a=C(0,s)*pow(momentum(z),2*p.l+1),b=C(0,t)*momentum(z-p.d);
 return (p.m-z)*((1.-a*p.c1)*(1.-b*p.c2)-a*b*p.x*p.x)
  -a*p.g1*p.g1*(1.-b*p.c2)-b*p.g2*p.g2*(1.-a*p.c1)-2.*a*b*p.x*p.g1*p.g2;
}
int main(int argc,char**argv){
 int id=atoi(argv[1]),task=atoi(argv[2]),n=argc>4?10:12000;
 vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
   mt19937_64 rng(1000000ULL*id+task*100000+i/40);auto u=[&](){return generate_canonical<double,53>(rng);};
   double a=(i%40)/39.; Model p{.4+.3*u(),1.,.4+.3*u(),.2+.3*u(),u()-.5,u()-.5,.3*u(),0};
   switch(id){
    case 12424:p.l=1;p.d=.35;p.g2=.8*a;break;
    case 6250:p.m=-.08+.16*a;p.d=.03;p.g1*=.22;p.g2*=.2;p.x*=2;break;
    case 12441:p.d=.8*a;p.m=.2+.45*a;p.g1=.8;p.g2=.6;break;
    case 15338:p.m=.7-a;p.d=1.6-.8*a;p.g1=.7;break;
    case 12115:p.d=1-a;p.c1=p.c2+(1-a)*p.c1;p.g1=p.g2+(1-a)*p.g1;break;
    case 1998:p.d=.55;p.c1=-1.-1.5*u();p.x=.9*a;p.m=.48;break;
    case 13280:p.m=.95+.1*a;p.d=1;p.g1*=.05*(task+1);p.g2=.4;break;
    case 14836:p.c1=-.2-4*a;p.g2=0;p.x=0;p.m=2.;break;
    case 1039:p.x=a;p.d=.25;p.g2=.2*(task+1);break;
    case 9997:p.l=1;p.m=.4;p.g1=.05+.8*a;p.d=2;break;
    case 5309:p.d=.5;p.x=.8*a;p.g2*=1.5;break;
    default:abort();
   }
   double err=0,inel=0,w1=0,w2=0;
   for(int j=0;j<512;j++){
     double z=2.5*(j+.5)/512;
     double k1=pow(sqrt(z),2*p.l+1),k2=sqrt(max(0.,z-p.d));
     double x=p.c1+p.g1*p.g1/(p.m-z),y=p.c2+p.g2*p.g2/(p.m-z),v=p.x+p.g1*p.g2/(p.m-z);
     C D=(1.-C(0,k1*x))*(1.-C(0,k2*y))+k1*k2*v*v;
     C s11=1.+C(0,2*k1)*(x-C(0,k2*(x*y-v*v)))/D;
     C s12=C(0,2*sqrt(k1*k2)*v)/D;
     if(z>p.d)err=max(err,abs(norm(s11)+norm(s12)-1));
     inel+=norm(s12);if(z<p.d)continue;
     w1+=norm((1.-C(0,k2*y))/D);w2+=norm(C(0,k1*v)/D);
   }
   ostringstream o;o<<setprecision(10)<<"{\"a\":"<<a<<",\"model\":["<<p.m<<","<<p.d<<","<<p.g1<<","<<p.g2<<","<<p.c1<<","<<p.c2<<","<<p.x<<","<<p.l<<"],\"unit_err\":"<<err<<",\"conversion\":"<<inel/512<<",\"source_sums\":["<<w1<<","<<w2<<"],\"roots\":[";
   int found=0;
   for(int s:{-1,1})for(int t:{-1,1}){
    vector<C> roots;
    for(double init:{-.6,-.1,.02,p.m,p.d-.02,p.d+.02,1.5})for(double imag:{-.01,-.3,.1}){
     C z(init,imag);
     for(int r=0;r<60;r++){
      C f=det(p,z,s,t);if(abs(f)<1e-11)break;
      C der=(det(p,z+1e-6,s,t)-det(p,z-1e-6,s,t))/2e-6;
      if(abs(der)<1e-14)break;
      C d=f/der;z-=d/max(1.,abs(d)/.35);
     }
     if(!(abs(z)<4&&abs(det(p,z,s,t))<1e-8))continue;
     if(any_of(roots.begin(),roots.end(),[&](C b){return abs(z-b)<1e-5;}))continue;
     roots.push_back(z);
     if(found++)o<<",";o<<"["<<s<<","<<t<<","<<z.real()<<","<<z.imag()<<","<<abs(det(p,z,s,t))<<"]";
    }
   }
   o<<"]}";rows[i]=o.str();
 }
 ofstream f(argv[3]);f<<"{\"pc\":"<<id<<",\"rows\":[";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}";
}
