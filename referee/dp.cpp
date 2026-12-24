// Referee's own exact solver (no MIP/SAT): weighted hitting set by bucket elimination (tree-decomposition DP) + branching on
// a few variables when the width is large. All weights are integers floor(2^44/a).
// Input (stdin), many instances: "id nclauses" then clauses "k a1..ak", then "|R| r1.." ; Output: id, minimum weight of hitting sets that do
// NOT contain R (=> second best), and the plain minimum over all sets computed without using R (if R empty: plain minimum).
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std; typedef long long ll; typedef vector<int> VI; const ll INF=1ll<<60; const ll S=1ll<<44;
int CAP=23; mt19937 rng(1);
struct P2{ ll a,b; }; // a: min with no R-element kept so far; b: min with some R-element kept
static inline P2 mul(P2 x,P2 y){ P2 z; z.a=min(INF,x.a+y.a); z.b=min(INF,min(x.b+min(y.a,y.b),x.a+y.b)); return z;}
static inline P2 mn(P2 x,P2 y){return {min(x.a,y.a),min(x.b,y.b)};}
unordered_set<int> R; long long branches=0,dps=0; int maxw=0;
P2 keepW(int v){ return R.count(v)?P2{INF,0}:P2{0,INF}; } P2 remW(int v){ return {S/v,INF}; }
typedef set<VI> CL;
struct Tab{ VI sc; vector<P2> t; };
double order(const vector<VI>&cl,VI&ord,int&w,VI*widest){ map<int,int> id; VI nm; for(auto&c:cl)for(int v:c)if(!id.count(v)){id[v]=nm.size();nm.push_back(v);} int n=nm.size(); 
  vector<vector<char>> A(n,vector<char>(n,0)); vector<VI> nb(n); auto add=[&](int i,int j){ if(i!=j&&!A[i][j]){A[i][j]=A[j][i]=1;nb[i].push_back(j);nb[j].push_back(i);} };
  for(auto&c:cl)for(int x:c)for(int y:c)add(id[x],id[y]); vector<char> dead(n,0); VI fill(n,-1); double cost=0;w=0;ord.clear();
  for(int s=0;s<n;s++){ int best=-1; double bk=1e18; for(int i=0;i<n;i++)if(!dead[i]){ if(fill[i]<0){int f=0; auto&q=nb[i]; for(size_t x=0;x<q.size();x++)for(size_t y=0;y<x;y++)f+=!A[q[x]][q[y]]; fill[i]=f;} double k=fill[i]*100.0+nb[i].size()+(rng()%1000)/1001.0; if(k<bk){bk=k;best=i;} }
    int v=best; dead[v]=1; VI q=nb[v]; cost+=ldexp(1.0,q.size()+1); if((int)q.size()>w){w=q.size(); if(widest){widest->clear();for(int x:q)widest->push_back(nm[x]);}} ord.push_back(nm[v]);
    for(int x:q){ nb[x].erase(find(nb[x].begin(),nb[x].end(),v)); }
    for(int x:q)for(int y:q)add(x,y); for(int x:q){fill[x]=-1;for(int y:nb[x])fill[y]=-1;} }
  return cost; }
double bestorder(const vector<VI>&cl,VI&ord,int&w,VI*wd,int tries){ double b=1e300; for(int i=0;i<tries;i++){VI o,q;int ww;double c=order(cl,o,ww,wd?&q:nullptr); if(c<b){b=c;ord=o;w=ww;if(wd)*wd=q;}} return b;}
P2 dp(const vector<VI>&cl,const VI&ord){ dps++; map<int,int> pos; for(size_t i=0;i<ord.size();i++)pos[ord[i]]=i; vector<vector<VI>> bc(ord.size()); vector<vector<Tab>> bt(ord.size()); P2 res{0,INF};
  for(auto&c:cl){int m=1e9;for(int v:c)m=min(m,pos[v]);bc[m].push_back(c);} 
  for(size_t i=0;i<ord.size();i++){ int v=ord[i]; set<int> s; for(auto&c:bc[i])s.insert(c.begin(),c.end()); for(auto&t:bt[i])s.insert(t.sc.begin(),t.sc.end()); s.erase(v); VI sc(s.begin(),s.end()); int w=sc.size(); maxw=max(maxw,w); VI full=sc; full.push_back(v); // v is top bit
    auto mask=[&](const VI&q){unsigned long long m=0;for(int x:q)for(int j=0;j<=w;j++)if(full[j]==x)m|=1ull<<j;return m;};
    vector<unsigned long long> cm,tm; for(auto&c:bc[i])cm.push_back(mask(c));
    // table scopes are stored sorted, but v may be in the middle: reorder so that v is last
    for(auto&t:bt[i]){ int k=t.sc.size(),p=find(t.sc.begin(),t.sc.end(),v)-t.sc.begin(); if(p!=k-1){ vector<P2> n(t.t.size()); for(size_t x=0;x<n.size();x++){ size_t lo=x&((1ull<<p)-1),b=x>>p&1,hi=x>>(p+1); n[lo|hi<<p|b<<(k-1)]=t.t[x]; } t.t.swap(n);} tm.push_back(mask(t.sc)); }
    Tab o;o.sc=sc;o.t.resize(1ull<<w); P2 kw=keepW(v),rw=remW(v); size_t nt=bt[i].size(); // bit=1 means removed
    for(unsigned long long x=0;x<(1ull<<w);x++){ P2 r{INF,INF}; for(int b=0;b<2;b++){ unsigned long long y=x|(unsigned long long)b<<w; bool ok=true; for(auto m:cm)if(!(y&m)){ok=false;break;} if(!ok)continue; P2 z=b?rw:kw; for(size_t k=0;k<nt;k++)z=mul(z,bt[i][k].t[_pext_u64(y,tm[k])]); r=mn(r,z);} o.t[x]=r; }
    vector<Tab>().swap(bt[i]); if(!w)res=mul(res,o.t[0]); else {int m=1e9;for(int x:sc)m=min(m,pos[x]);bt[m].push_back(move(o));} }
  return res; }
// simplify: returns weight of forced; vars vanishing from all clauses become free
P2 solve(vector<VI> cl,set<int> vars,int depth); 
P2 freev(int v){ return mn(keepW(v),remW(v)); }
P2 comp(vector<VI> cl,int depth){ VI ord,wd;int w; double c=bestorder(cl,ord,w,&wd,depth?3:20); if(w<=CAP) return dp(cl,ord);
  // branch: candidate variables = members of the widest bag, try the ones in most clauses
  map<int,int> deg; for(auto&c:cl)for(int v:c)deg[v]++; sort(wd.begin(),wd.end(),[&](int x,int y){return deg[x]>deg[y];}); double bb=1e300;int bv=wd[0]; for(int i=0;i<(int)wd.size()&&i<12;i++){ int v=wd[i]; vector<VI> c1; for(auto&c:cl){VI q;for(int x:c)if(x!=v)q.push_back(x); c1.push_back(q);} VI o;int ww;double k=bestorder(c1,o,ww,nullptr,2); if(k<bb){bb=k;bv=v;} }
  branches++; set<int> vars; for(auto&c:cl)vars.insert(c.begin(),c.end()); vars.erase(bv); vector<VI> c0,c1; for(auto&c:cl){ if(find(c.begin(),c.end(),bv)==c.end()){c0.push_back(c);c1.push_back(c);} else {VI q;for(int x:c)if(x!=bv)q.push_back(x);c1.push_back(q);} }
  P2 A=mul(remW(bv),solve(c0,vars,depth+1)); P2 B=mul(keepW(bv),solve(c1,vars,depth+1)); (void)c; return mn(A,B); }
P2 solve(vector<VI> cl,set<int> vars,int depth){ P2 res{0,INF}; 
  for(bool ch=true;ch;){ ch=false; for(auto&c:cl)if(c.empty())return {INF,INF};
    // clause domination and duplicates
    sort(cl.begin(),cl.end(),[](const VI&a,const VI&b){return a.size()!=b.size()?a.size()<b.size():a<b;}); vector<VI> k; map<int,vector<int>> by; for(auto&c:cl){ bool d=false; for(int v:c){for(int j:by[v])if(includes(c.begin(),c.end(),k[j].begin(),k[j].end())){d=true;break;} if(d)break;} if(d)continue; for(int v:c)by[v].push_back(k.size()); k.push_back(c);} cl.swap(k);
    // unit
    set<int> un; for(auto&c:cl)if(c.size()==1)un.insert(c[0]); if(!un.empty()){ch=true; for(int v:un){res=mul(res,remW(v));vars.erase(v);} vector<VI> n; for(auto&c:cl){bool h=false;for(int v:c)h|=un.count(v); if(!h)n.push_back(c);} cl.swap(n); continue;}
    // element domination a by b, b>a (cheaper), b not in R
    set<int> drop; for(auto&kv:by){ int a=kv.first; auto&q=kv.second; if(q.empty())continue; for(int b:cl[q[0]])if(b>a&&!R.count(b)&&!drop.count(b)){ bool all=true; for(int j:q)if(!binary_search(cl[j].begin(),cl[j].end(),b)){all=false;break;} if(all){drop.insert(a);break;} } }
    if(!drop.empty()){ch=true; for(int v:drop){res=mul(res,keepW(v));vars.erase(v);} for(auto&c:cl){VI n;for(int v:c)if(!drop.count(v))n.push_back(v);c.swap(n);} } }
  // NOTE keepW(v) for dropped v is right: strictly better to keep v, and it stays a non-superset of R
  set<int> in; for(auto&c:cl)in.insert(c.begin(),c.end()); for(int v:vars)if(!in.count(v))res=mul(res,freev(v));
  // components
  map<int,int> par; for(int v:in)par[v]=v; function<int(int)> f=[&](int x){while(par[x]!=x)x=par[x]=par[par[x]];return x;}; for(auto&c:cl)for(int v:c)par[f(v)]=f(c[0]); map<int,vector<VI>> g; for(auto&c:cl)g[f(c[0])].push_back(c);
  for(auto&kv:g){ res=mul(res,comp(kv.second,depth)); if(res.a>=INF&&res.b>=INF)break; } return res; }
int main(int ac,char**av){ if(ac>1)CAP=atoi(av[1]); string id;int n; while(cin>>id>>n){ vector<VI> cl(n); set<int> vars; for(auto&c:cl){int k;cin>>k;c.resize(k);for(int&x:c)cin>>x;sort(c.begin(),c.end());vars.insert(c.begin(),c.end());} int k;cin>>k;R.clear();ll rs=0;for(int i=0;i<k;i++){int x;cin>>x;R.insert(x);rs+=S/x;}
    auto t0=chrono::steady_clock::now(); branches=dps=0;maxw=0; P2 z=solve(cl,vars,0); double t=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); printf("%s supersets_min=%lld Rsum=%lld nonsup_min=%lld time=%.2f branches=%lld dps=%lld width=%d\n",id.c_str(),z.a,rs,z.b,t,branches,dps,maxw); fflush(stdout);} }
