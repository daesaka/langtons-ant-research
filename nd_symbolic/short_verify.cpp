// Exact finite-dimensional colour-trace verification with a drift cutoff.
// Build: g++ -O3 -std=c++17 nd_symbolic/short_verify.cpp -o short_verify
// Run: ./short_verify DIMENSION
// See finite_results.csv for the output schema.
// A hash match is verified using exact lattice coordinates.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;using I=int32_t;
U mix(U x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
struct Trace{
 int n;vector<U>w;vector<uint8_t> tr;vector<I> snap;vector<I> x;vector<int8_t>s;U h=0;int axis=0;
 Trace(int n,int N):n(n),w(n),x(n),s(n,1){for(int i=0;i<n;i++)w[i]=mix(1234567ULL+i*193ULL);tr.reserve(N);snap.reserve(uint64_t(N)+n);}
 void checkpoint(){if(axis==0)snap.insert(snap.end(),x.begin(),x.end());}
 void advance(bool black){int next=axis+1==n?0:axis+1;if(black)s[next]=-s[next];else s[axis]=-s[axis];I d=s[next];tr.push_back(black|((d<0)<<1));x[next]+=d;h+=U(int64_t(d))*w[next];axis=next;}
 // exact coordinate of visited cell at time t from a checkpoint and <=n-1 steps.
 bool equals(int t,const I*pos,const I*drift=nullptr,int k=0)const{
   int b=t/n*n,r=t%n;const I*a=snap.data()+b;
   // order of coordinates visited within block: 1,2,...,n-1,0.
   if(int64_t(a[0])!=int64_t(pos[0])+(drift?int64_t(k)*drift[0]:0))return false; // r<n, axis 0 hasn't moved yet
   for(int i=1;i<n;i++){
    I v=a[i];if(i<=r)v+=(tr[b+i-1]&2)?-1:1;
    if(int64_t(v)!=int64_t(pos[i])+(drift?int64_t(k)*drift[i]:0))return false;
   }return true;
 }
};
struct Flat{
 const Trace&t;size_t mask;vector<U>key;vector<int32_t>val;size_t held=0;
 Flat(const Trace&t,size_t maxentries):t(t){size_t cap=16;while(cap<maxentries*1.4+1)cap*=2;mask=cap-1;key.resize(cap);val.resize(cap);}
 size_t home(U k)const{return mix(k)&mask;}
 size_t lookup(U k)const{size_t i=home(k);while(val[i] && key[i]!=k)i=(i+1)&mask;return i;}
 void remove(size_t i){ // backward-shift deletion preserves the linear-probing invariant
  size_t j=(i+1)&mask;
  while(val[j]){
   size_t h=home(key[j]);
   if(((j-h)&mask)>=((j-i)&mask)){key[i]=key[j];val[i]=val[j];i=j;}
   j=(j+1)&mask;
  }
  val[i]=0;held--;
 }
 void insert_raw(U h,int time){size_t i=lookup(h);if(val[i])throw runtime_error("unexpected duplicate");key[i]=h;val[i]=time+1;held++;}
 bool toggle(U h,int time,const I*p){
  size_t i=lookup(h);
  if(val[i]){if(!t.equals(val[i]-1,p))throw runtime_error("coordinate hash collision");remove(i);return true;}
  key[i]=h;val[i]=time+1;held++;return false;
 }
 bool contains(U h,const I*p,const I*d,int k)const{
  size_t i=lookup(h);if(!val[i])return false;
  if(!t.equals(val[i]-1,p,d,k))throw runtime_error("coordinate hash collision");
  return true;
 }
};

// Candidate transient and color-period words defined by gaps between black reads.
vector<int> expand(initializer_list<pair<int,int>> seq){
 vector<int> v;for(auto [d,k]:seq){if(k<0)throw runtime_error("negative repeat");for(int j=0;j<k;j++)v.push_back(d);}return v;
}
vector<int> transient_gaps(int n){
 int L=2*n+1,K=2*n-2;
 return expand({{2*n,1},{L,2*n-2},{1,2*n-1},{2,1},{L,n-3},{2,2},{L,2*n-5},{1,1},{2,1},{L,n-3},{2,1},{1,n-3},{n+4,1},{K,1},{n+3,1},{K,1},{n+3,1},{2*n-4,1},{2,1},{1,1},{L,2*n-3},{1,1},{3,1},{1,1},{L,1}});
}
vector<int> periodic_gaps(int n){
 int L=2*n+1,M=2*n-1,K=2*n-2;
 return expand({{L,n-6},{2,1},{M,1},{n+4,1},{M,3},{n+4,1},{K,1},{M,1},{n+4,1},{K,1},{1,1},{L,2*n-3},{1,1},{2,1},{M,2},{n+4,1},{M,1},{K,1},{n+4,1},{M,1},{K,1},{1,4},{L,2*n-6},{1,1},{2,1},{M,1},{n+4,1},{M,2},{n+3,1},{M,2},{n+3,1},{M,1},{K,1},{M,1},{n+5,1},{M,1},{K,1},{M,1},{n+5,1},{M,1},{2*n-3,1},{M,2},{n+7,1},{M,1},{2*n-3,1},{1,1},{L,2*n-3},{1,1},{3,1},{K,1},{2,1},{1,3}});
}


struct Sim {
 int n,h=0;vector<int> x,s; 
 Sim(int n):n(n),x(n),s(n,1){}
 int step(int b){
  int j=(h+1)%n;
  s[b?j:h]*=-1;x[j]+=s[j];h=j;return j;
 }
};
pair<long long,long long> projrange(const vector<uint8_t>& w,const vector<int>& l){
 Sim p(l.size());long long x=0,lo=0,hi=0;
 for(int b:w){int j=p.step(b);x+=p.s[j]*l[j];lo=min(lo,x);hi=max(hi,x);}
 return {lo,hi};
}
int main(int argc,char**argv){
 try{
  if(argc!=2)return 2;
  int n=stoi(argv[1]);int T=16*n*n-8*n+2,Q=14*n*n+44*n+10;
  auto tg=transient_gaps(n),pg=periodic_gaps(n);
  vector<uint8_t> pre(T,0),cycle(Q,0);
  int bt=0;for(int d:tg){bt+=d;if(bt<T)pre[bt]=1;}if(bt!=T)throw runtime_error("transient length");
  bt=0;for(int d:pg){cycle[bt]=1;bt+=d;}if(bt!=Q)throw runtime_error("cycle length");
  Sim q(n),t(n);for(int b:cycle)q.step(b);for(int b:pre)t.step(b);
  int g=gcd(n,q.h),m=n/g;
  vector<int> l(n,0);int i=0;l[0]=1;
  for(int j=1;j<m;j++){int nx=(i+q.h)%n;l[nx]=l[i]*q.s[nx];i=nx;}
  for(int i=0;i<n;i++)if(l[i]!=l[(i+q.h)%n]*q.s[(i+q.h)%n])throw runtime_error("not invariant");
  long long delta=0;for(int i=0;i<n;i++)delta+=l[i]*q.x[i];
  if(delta==0)throw runtime_error("zero projected drift");
  if(delta>0){for(auto &x:l)x=-x;delta=-delta;}
  vector<int> lt(n);long long tL=0;
  for(int i=0;i<n;i++){lt[i]=t.s[i]*l[(i-t.h+n)%n];tL+=lt[i]*t.x[i];}
  auto [ql,qh]=projrange(cycle,l);auto [tl,th]=projrange(pre,lt);tl-=tL;th-=tL;
  int D=(qh-ql)/(-delta);int K=(qh>=tl?(qh-tl)/(-delta):-1);
  int blocks=max(D,K+1)+1;
  int N=T+blocks*Q;
  Trace z(n,N);Flat board(z,N+1);
  for(int j=0;j<N;j++){
    z.checkpoint();bool b=board.toggle(z.h,j,z.x.data());
    if(b!=(j<T?pre[j]:cycle[(j-T)%Q]))throw runtime_error("color mismatch at "+to_string(j));
    z.advance(b);
  }
  cout<<n<<","<<T<<","<<Q<<","<<g<<","<<m<<","<<delta<<","<<ql<<","<<qh<<","<<tl<<","<<th<<","<<D<<","<<K<<","<<blocks<<","<<N<<",certified\n";
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<"\n";return 1;}
}
