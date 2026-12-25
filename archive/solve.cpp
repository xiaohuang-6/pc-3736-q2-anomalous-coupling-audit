#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
constexpr double pi=M_PI;
double sq(double x){return x*x;}

int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]);bool test=argc>4;
 int n=test?8:8192;vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
  mt19937_64 gen(((uint64_t)id<<32)+((uint64_t)t<<24)+i);
  uniform_real_distribution<double> uni; normal_distribution<double> norm;
  auto U=[&](){return uni(gen);};auto G=[&](){return norm(gen);};
  ostringstream s;s<<setprecision(11)<<'[';int col=0;
  auto put=[&](double a){if(col++)s<<',';s<<a;};

 double nt=6+2*t,V=id==3736?20*(1<<t):40+120*U(),a=.0003*pow(300.,U()),b=id==3736?.3*U():0.,l=a*V*(id==13894?1+(U()*30-10)/sq(nt):1.);
 poisson_distribution<int> one(l*(1-b)/2),two(b?l*b/8:1.);
 int B=test?8:64,N=test?128:4096;double s1=0,s2=0,u1=0,u2=0;
 for(int j=0;j<B;j++){double m=0,h=0;
 for(int k=0;k<N;k++){int q=one(gen);q-=one(gen);if(b){q+=2*two(gen);q-=2*two(gen);}m+=sq(q);h+=sq(sq(q));}
 double k2=m/N/V,k4=(h-3*(m*m-h)/(N-1))/N/V,y=(k4-k2)/12;
 s1+=k2;s2+=sq(k2);u1+=y;u2+=y*y;}
 auto se=[&](double x,double y){return sqrt(max(0.,y/B-sq(x/B))/(B-1));};
 for(double v:{V,nt,a,b,l/V,s1/B,se(s1,s2),l*b/4/V,u1/B,se(u1,u2)})put(v);
  rows[i]=s.str()+"]";
 }
 ofstream f(argv[3]);f<<R"({"pc":)"<<id<<R"(,"task":)"<<t<<R"(,"columns":["volume","Nt","chi_cont","cluster_fraction","k2_true","k2_observed","k2_err","charge2_true","charge2_observed","charge2_err"],"rows":[)";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}\n";
}
