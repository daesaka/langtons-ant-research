// Exact, memory-efficient certificate for proposed all-white highway start and period.
// Build: g++ -O3 -std=c++17 langton_nd_verify.cpp -o langton_nd_verify
// Run: ./langton_nd_verify DIM START PERIOD
// Output: dimension,certified,steps,transient,period,drift_L1,drift_L2_sq,
// drift_nonzero,black_at_start,black_delta,drift,primitive_word_period,earliest_for_period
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
int main(int argc,char**argv){
 try{
  if(argc!=4)return 2;
  int n=stoi(argv[1]),start=stoi(argv[2]),P=stoi(argv[3]),N=start+P;
  if(n<2||start<1||P<1||P%n)return 2;
  Trace t(n,N);Flat B0(t,start+1);vector<I>maxx(n,0),minx(n,0);
  auto bound=[&](const vector<I>&p){int i=t.axis;maxx[i]=max(maxx[i],p[i]);minx[i]=min(minx[i],p[i]);};
  for(int j=0;j<start;j++){t.checkpoint();bool b=B0.toggle(t.h,j,t.x.data());t.advance(b);bound(t.x);}
  auto x0=t.x;auto s0=t.s;int a0=t.axis; auto max0=maxx,min0=minx;
  Flat B1(t,N);for(size_t i=0;i<B0.val.size();i++)if(B0.val[i])B1.insert_raw(B0.key[i],B0.val[i]-1);
  for(int j=start;j<N;j++){t.checkpoint();bool b=B1.toggle(t.h,j,t.x.data());t.advance(b);bound(t.x);}
  vector<I>d(n);for(int i=0;i<n;i++)d[i]=t.x[i]-x0[i];
  if(t.axis!=a0||t.s!=s0)throw runtime_error("orientation not restored");
  int k=max_element(d.begin(),d.end(),[](I a,I b){return abs(a)<abs(b);})-d.begin();
  if(!d[k])throw runtime_error("zero drift");
  int sign=d[k]>0?1:-1,dk=abs(d[k]);
  int64_t limit=sign>0?max(maxx[k],max0[k]+dk):max(-minx[k],-min0[k]+dk);
  U hd=0;for(int i=0;i<n;i++)hd+=U(int64_t(d[i]))*t.w[i];
  // Verify B_end(a+j*d)==B_start(a+(j-1)*d), for every visited a, every j>=1.
  // The coordinate k gives a finite upper bound on j, since both sets are finite.
  vector<I>p=x0;U h=0;for(int i=0;i<n;i++)h+=U(int64_t(p[i]))*t.w[i];
  for(int j=start;j<N;j++){
   int J=int((limit-int64_t(sign)*p[k])/dk);
   for(int q=1;q<=J;q++){
    if(B1.contains(h+U(q)*hd,p.data(),d.data(),q)!=B0.contains(h+U(q-1)*hd,p.data(),d.data(),q-1))
     throw runtime_error("future color mismatch at step "+to_string(j)+", cycle "+to_string(q));
   }
   int a=(j+1)%n,Istep=(t.tr[j]&2)?-1:1;p[a]+=Istep;h+=U(int64_t(Istep))*t.w[a];
  }
  // Primitive period of the infinite color/signed-direction sequence, with cyclic axis phase.
  vector<int>pi(P);for(int i=1;i<P;i++){int j=pi[i-1];while(j && t.tr[start+i]!=t.tr[start+j])j=pi[j-1];if(t.tr[start+i]==t.tr[start+j])++j;pi[i]=j;}
  int primitive=P-pi[P-1];if(P%primitive)primitive=P;primitive=lcm(primitive,n);
  bool earliest=t.tr[start-1]!=t.tr[N-1];
  int64_t l1=0,l2=0;int nn=0;for(int z:d){l1+=abs(int64_t(z));l2+=int64_t(z)*z;nn+=z!=0;}
  cout<<n<<",highway,"<<N<<","<<start<<","<<P<<","<<l1<<","<<l2<<","<<nn<<","<<B0.held<<","<<int64_t(B1.held)-int64_t(B0.held)<<",\"";
  for(int i=0;i<n;i++){if(i)cout<<" ";cout<<d[i];}cout<<"\","<<primitive<<","<<int(earliest)<<"\n";
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<"\n";return 1;}
}
