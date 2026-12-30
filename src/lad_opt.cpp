// Order of the 23 Laderman products that needs few field additions. Registers are never restored between products:
// each side (A, B, output) keeps a basis of F2^9; making a row equal to a target costs (weight in the current basis - 1) additions.
// For the output, adding a product to the set U of entries is the dual problem (rows of the inverse transpose), same cost rule.
#include <cstdio>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <ctime>
using namespace std; typedef unsigned u; 
u T[3][23]; mt19937 R;
struct B{u r[9];}; // rows as masks
u coef(const B&b,u t){ // solve t = xor of rows
  u r[9],c[9];for(int i=0;i<9;i++){r[i]=b.r[i];c[i]=1u<<i;}u x=0;int k=0;
  for(int p=0;p<9;p++){int q=-1;for(int i=k;i<9;i++)if(r[i]>>p&1){q=i;break;}if(q<0)continue;swap(r[q],r[k]);swap(c[q],c[k]);
    for(int i=0;i<9;i++)if(i!=k&&(r[i]>>p&1)){r[i]^=r[k];c[i]^=c[k];}if(t>>p&1){t^=r[k];x^=c[k];}k++;}
  return x;}
typedef vector<pair<int,int>> V; // (src,dst)
int restore(B b,V*o){ // greedy: elimination to the identity, best column order tried by caller
  int n=0;auto w=[&](const B&x){int s=0;for(int i=0;i<9;i++)s+=__builtin_popcount(x.r[i]);return s;};
  while(true){int s=w(b);if(s==9){bool id=1;for(int i=0;i<9;i++)id&=b.r[i]==(1u<<i);if(id)return n;}
    int bi=-1,bj=0,bs=s;for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(i!=j){int d=s-__builtin_popcount(b.r[j])+__builtin_popcount(b.r[j]^b.r[i]);if(d<bs||(d==bs&&bi>=0&&R()%3==0&&bs<s)){bs=d;bi=i;bj=j;}}
    if(bi<0){ // stuck: plain elimination
      for(int p=0;p<9;p++){if(!(b.r[p]>>p&1)){for(int i=0;i<9;i++)if(i!=p&&(b.r[i]>>p&1)&&i>p){b.r[p]^=b.r[i];if(o)o->push_back({i,p});n++;break;}}
        if(!(b.r[p]>>p&1))return 999;
        for(int i=0;i<9;i++)if(i!=p&&(b.r[i]>>p&1)){b.r[i]^=b.r[p];if(o)o->push_back({p,i});n++;}}
      return n;}
    b.r[bj]^=b.r[bi];if(o)o->push_back({bi,bj});n++;}}
int side(int s,const vector<int>&ord,const vector<int>&pick,vector<V>*o,vector<int>*at){
  B b;for(int i=0;i<9;i++)b.r[i]=1u<<i;int n=0;
  for(int k=0;k<23;k++){u c=coef(b,T[s][ord[k]]);int m=__builtin_popcount(c),h=pick[ord[k]]%m,t=-1;for(int i=0,q=0;i<9;i++)if(c>>i&1){if(q==h)t=i;q++;}
    V v;for(int i=0;i<9;i++)if((c>>i&1)&&i!=t){b.r[t]^=b.r[i];v.push_back({i,t});n++;}if(o){o->push_back(v);at->push_back(t);}}
  V v;n+=restore(b,o?&v:0);if(o)o->push_back(v);return n;}
int main(int c,char**a){R.seed(atoi(a[1]));double sec=atof(a[2]);for(int s=0;s<3;s++)for(int m=0;m<23;m++)scanf("%u",&T[s][m]);
  vector<int>best;int bc=9999;vector<int>bp[3];unsigned bs0=0;clock_t t0=clock();
  while((clock()-t0)/(double)CLOCKS_PER_SEC<sec){vector<int>o(23);for(int i=0;i<23;i++)o[i]=i;shuffle(o.begin(),o.end(),R);vector<int>p[3];int e[3];
    for(int s=0;s<3;s++){p[s].resize(23);for(int&x:p[s])x=R()%9;e[s]=side(s,o,p[s],0,0);}
    int E=e[0]+e[1]+e[2];const int N=60000;
    for(int it=0;it<N;it++){double Te=2.5*pow(.08,it/(double)N);
      if(R()%2){auto q=o;int i=R()%23,j=R()%23;int x=q[i];q.erase(q.begin()+i);q.insert(q.begin()+j,x);int f[3],F=0;for(int s=0;s<3;s++)F+=f[s]=side(s,q,p[s],0,0);
        if(F<=E||exp((E-F)/Te)>R()/4294967296.){o=q;E=F;for(int s=0;s<3;s++)e[s]=f[s];}}
      else{int s=R()%3,m=R()%23,x=p[s][m];p[s][m]=R()%9;int f=side(s,o,p[s],0,0);if(f<=e[s]||exp((e[s]-f)/Te)>R()/4294967296.){E+=f-e[s];e[s]=f;}else p[s][m]=x;}
      if(E<bc){ // restore() is random in ties: store the explicit additions
        vector<V>v[3];vector<int>at[3];int n=0;for(int s=0;s<3;s++)n+=side(s,o,p[s],&v[s],&at[s]);
        if(n<bc){bc=n;FILE*f=fopen(a[3],"w");fprintf(f,"%d\n",n);for(int x:o)fprintf(f,"%d ",x);fprintf(f,"\n");for(int s=0;s<3;s++){for(int x:at[s])fprintf(f,"%d ",x);fprintf(f,"\n");for(auto&z:v[s]){for(auto&y:z)fprintf(f,"%d,%d ",y.first,y.second);fprintf(f,";");}fprintf(f,"\n");}fclose(f);}}}}
  printf("%d\n",bc);}
