// Exact all-white cyclic-plane Langton ant on Z^n.
// Build: g++ -O3 -std=c++17 langton_nd.cpp -o langton_nd
// Run: ./langton_nd DIM MAX_STEPS
// Output one CSV row: dim,status,steps,transient,period,L1,L2_squared,nonzero,black_at_start,black_delta,drift,max_candidate
#include <bits/stdc++.h>
using namespace std;
using I=int32_t; using U=uint64_t;
U mix(U x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
struct Hasher{size_t operator()(U x)const{return mix(x);}};
struct Geometry{
 int n; vector<U>w;
 Geometry(int n):n(n),w(n){for(int i=0;i<n;i++)w[i]=mix(1234567ULL+i*193ULL);}
 U hash(const I*p)const{U h=0; for(int i=0;i<n;i++)h+=U(int64_t(p[i]))*w[i];return h;}
};
struct Sites{
 const Geometry &g; unordered_map<U,uint32_t,Hasher> m; vector<I> a; vector<uint32_t> freeids;
 Sites(const Geometry&g,size_t capacity=0):g(g){
  if(capacity){m.reserve(capacity);a.reserve(capacity*g.n);}
 }
 const I* ptr(uint32_t i)const{return a.data()+size_t(i)*g.n;}
 bool same(uint32_t i,const I*p)const{return equal(p,p+g.n,ptr(i));}
 bool toggle(const I*p,U key){
   auto it=m.find(key);
   if(it!=m.end()){
     // Hash only indexes the actual exact coordinates. Abort on any collision.
     if(!same(it->second,p))throw runtime_error("coordinate hash collision");
     freeids.push_back(it->second);m.erase(it);return true;
   }
   uint32_t id;
   if(freeids.empty()){id=a.size()/g.n;a.insert(a.end(),p,p+g.n);}
   else{id=freeids.back();freeids.pop_back();copy(p,p+g.n,a.data()+size_t(id)*g.n);}
   m.emplace(key,id);return false;
 }
 size_t size()const{return m.size();}
};
struct Ant{
 const Geometry&g; Sites b;vector<I> p;vector<int8_t>s;int axis=0;U hash=0;
 Ant(const Geometry&g,size_t cap=0):g(g),b(g,cap),p(g.n),s(g.n,1){}
 uint8_t step(){
  bool black=b.toggle(p.data(),hash);
  int next=axis+1==g.n?0:axis+1;
  // white: old forward sign changes, next sign stays; black: opposite.
  if(black)s[next]=-s[next];else s[axis]=-s[axis];
  I d=s[next];p[next]+=d;
  hash+=U(int64_t(d))*g.w[next];axis=next;
  return uint8_t(black | ((d<0)<<1));
 }
};
struct Result{bool ok=false;bool closed=false;int start=-1,p=-1;vector<I>d;int64_t black0=0,delta=0;};
int64_t floor_div(int64_t a,int64_t b){int64_t q=a/b,r=a%b;if(r && ((r<0)!=(b<0)))--q;return q;}
struct Lines{
 const Geometry&g;const vector<I>&d;int k;
 struct Info{uint32_t idx;int64_t q;};
 unordered_map<U,Info,Hasher> m;vector<I>a,buf;
 Lines(const Geometry&g,const vector<I>&d):g(g),d(d),k(0),buf(g.n){while(!d[k])k++;}
 pair<U,int64_t> key(const I*p){
   int64_t q=floor_div(p[k],d[k]);
   for(int i=0;i<g.n;i++){int64_t v=int64_t(p[i])-q*d[i];if(v<INT32_MIN||v>INT32_MAX)throw runtime_error("canonical coordinate overflow");buf[i]=I(v);}
   return {g.hash(buf.data()),q};
 }
 void check(const Info&v){if(!equal(buf.begin(),buf.end(),a.data()+size_t(v.idx)*g.n))throw runtime_error("line hash collision");}
 void visit(const I*p){auto [h,q]=key(p);auto it=m.find(h);if(it==m.end()){uint32_t idx=a.size()/g.n;a.insert(a.end(),buf.begin(),buf.end());m.emplace(h,Info{idx,q});}else{check(it->second);it->second.q=min(it->second.q,q);}}
 bool ahead(const I*p){auto [h,q]=key(p);auto it=m.find(h);if(it==m.end())return false;check(it->second);return q>it->second.q;}
};
Result certify(const Geometry&g,const vector<uint8_t>&tr,int t0,int p){
 Result r;r.start=t0;r.p=p;r.d.assign(g.n,0);
 for(int t=t0;t<t0+p;t++)r.d[(t+1)%g.n]+=(tr[t]&2)?-1:1;
 bool zero=all_of(r.d.begin(),r.d.end(),[](I d){return !d;});
 Ant ant(g);for(int t=0;t<t0;t++)ant.step();r.black0=ant.b.size();auto start=ant.p;auto signs=ant.s;auto axis=ant.axis;
 Sites defect(g);vector<I> tmp(g.n);
 // B symmetric difference (B+d), then toggle once per visit in first period (H).
 if(!zero)for(auto [h,id]:ant.b.m){auto a=ant.b.ptr(id);defect.toggle(a,h);for(int i=0;i<g.n;i++)tmp[i]=a[i]+r.d[i];defect.toggle(tmp.data(),g.hash(tmp.data()));}
 unique_ptr<Lines> lines;if(!zero)lines=make_unique<Lines>(g,r.d);
 for(int t=t0;t<t0+p;t++){
   if(lines)lines->visit(ant.p.data());
   defect.toggle(ant.p.data(),ant.hash);
   if(ant.step()!=tr[t])throw runtime_error("trace mismatch");
 }
 if(ant.axis!=axis || ant.s!=signs)return r;
 for(int i=0;i<g.n;i++)if(ant.p[i]-start[i]!=r.d[i])throw runtime_error("drift mismatch");
 r.delta=int64_t(ant.b.size())-r.black0;
 if(zero){r.closed=defect.size()==0;r.ok=r.closed;return r;}
 // On each translation line, all defects strictly ahead of its first
 // visited point must vanish. This is necessary/sufficient for every
 // subsequent translated period to see exactly the same cell colors.
 for(auto [h,id]:defect.m)if(lines->ahead(defect.ptr(id)))return r;
 r.ok=true;return r;
}
pair<int,int> candidate(const vector<uint8_t>&tr,int n){
 int N=tr.size();vector<int>z(N);int l=0,r=0;
 for(int i=1;i<N;i++){
  if(i<r)z[i]=min(r-i,z[i-l]);
  while(i+z[i]<N && tr[N-1-z[i]]==tr[N-1-i-z[i]])++z[i];
  if(i+z[i]>r){l=i;r=i+z[i];}
 }
 for(int p=n;p<=N/2;p+=n)if(z[p]>=p)return {N-p-z[p],p};
 return {-1,-1};
}
void output(int n,const string&status,int steps,const Result&r,int cand){
 int64_t l1=0,l2=0;int nn=0;for(int d:r.d){l1+=abs(int64_t(d));l2+=int64_t(d)*d;nn+=d!=0;}
 cout<<n<<","<<status<<","<<steps<<","<<(r.ok?r.start:-1)<<","<<(r.ok?r.p:-1)<<","<<l1<<","<<l2<<","<<nn<<","<<r.black0<<","<<r.delta<<",\"";
 for(size_t i=0;i<r.d.size();i++){if(i)cout<<" ";cout<<r.d[i];}cout<<"\","<<cand<<"\n";
}
int main(int argc,char**argv){
 try{
  int n=stoi(argv[1]),N=stoi(argv[2]);if(n<2||N<1)return 2;
  Geometry g(n);vector<uint8_t>tr;tr.reserve(N);int lastcand=-1;set<pair<int,int>>tried;
  vector<int>checks={min(N,20000),min(N,100000),min(N,400000),N};sort(checks.begin(),checks.end());checks.erase(unique(checks.begin(),checks.end()),checks.end());
  Ant ant(g);Result result;
  for(int T:checks){
   while(int(tr.size())<T)tr.push_back(ant.step());
   auto [t0,p]=candidate(tr,n);if(p<0)continue;lastcand=p;
   if(!tried.insert({t0,p}).second)continue;
   auto r=certify(g,tr,t0,p);
   if(r.ok){output(n,r.closed?"closed":"highway",T,r,p);return 0;}
  }
  output(n,"not_found",N,result,lastcand);
 }catch(const exception&e){cerr<<"error: "<<e.what()<<"\n";return 1;}
}
