// Labels each start with the longest match (kmin..s) starting there. Test: compare with brute force. Measure: count work.
#include <bits/stdc++.h>
using namespace std; typedef unsigned __int128 K; typedef long long ll;
int S,B; K MASK;
vector<int> par,dep; int lca(int a,int b){while(a!=b){if(dep[a]<dep[b])swap(a,b);a=par[a];}return a;}
inline int code(char c){switch(c&~32){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;}return -1;}
inline int lcsuf(K a,K b){K x=a^b; if(!x)return S; uint64_t hi=x>>64,lo=x; int lz=hi?__builtin_clzll(hi):64+__builtin_clzll(lo); lz-=128-S*B; return lz/B;}
string rc(const string&s){string r(s.rbegin(),s.rend());for(char&c:r)c="TGCA"[code(c)];return r;}
struct Idx{vector<K>x;vector<uint8_t>v;vector<uint8_t>L;};
// colex key: last character most significant
Idx build(const vector<pair<string,int>>&seqs,bool pad){
  vector<pair<K,uint8_t>> e; 
  for(auto&pr:seqs)for(int o=0;o<2;o++){string t=o?rc(pr.first):pr.first;K k=0;
    for(size_t j=0;j<t.size();j++){k=(k>>B)|((K)(code(t[j])+(pad?1:0))<<((S-1)*B)); if(pad||(int)j>=S-1)e.push_back({k,(uint8_t)pr.second});}}
  sort(e.begin(),e.end()); Idx I; for(auto&p:e){if(I.x.empty()||I.x.back()!=p.first){I.x.push_back(p.first);I.v.push_back(p.second);}else I.v.back()=lca(I.v.back(),p.second);}
  size_t n=I.x.size(); I.L.assign(n+1,0); for(size_t i=1;i<n;i++)I.L[i]=lcsuf(I.x[i],I.x[i-1]); return I;}
vector<uint8_t> prime(const Idx&I,int k){auto v=I.v;size_t n=v.size();for(size_t a=0;a<n;){size_t b=a+1;int l=v[a];while(b<n&&I.L[b]>=k)l=lca(l,v[b++]);for(size_t t=a;t<b;t++)v[t]=l;a=b;}return v;}
int ROOT=0;
void ms(const Idx&I,const string&q,bool pad,vector<uint32_t>&p,vector<uint8_t>&l){size_t m=q.size();p.assign(m,0);l.assign(m,0);K k=0;
  vector<pair<K,uint32_t>> qs(m);for(size_t j=0;j<m;j++){k=(k>>B)|((K)(code(q[j])+(pad?1:0))<<((S-1)*B));qs[j]={k,(uint32_t)j};}
  sort(qs.begin(),qs.end());size_t r=0,n=I.x.size();for(auto&w:qs){while(r<n&&I.x[r]<w.first)r++;int lim=min<ll>(S,w.second+1);
    int a=r<n?min(lim,lcsuf(I.x[r],w.first)):0,b=r?min(lim,lcsuf(I.x[r-1],w.first)):0; if(a>=b){p[w.second]=r;l[w.second]=a;}else{p[w.second]=r-1;l[w.second]=b;}}}
struct Stat{ll starts=0,full=0,skip=0,sweeps=0,work=0,mx=0;};
void longest(const Idx&I,const vector<uint8_t>*vm,int kmin,const vector<uint32_t>&p,const vector<uint8_t>&l,vector<int>&lab,vector<int>&len,Stat&st){
  ll m=p.size();lab.assign(m,-1);len.assign(m,0);
  for(ll j=0;j<m;j++){ll s0=j-l[j]+1,s1=j+1<m?(j+1)-(ll)l[j+1]+1:m; s1=min(s1,j+1-kmin+1); if(s1<=s0)continue;
    ll a=p[j],b=a+1;int cur=I.v[a];st.starts+=s1-s0; ll i=s0;
    if(l[j]==S){lab[i]=cur;len[i]=S;st.full++;i++; if(i>=s1)continue;}
    int stop=vm?(*vm)[a]:ROOT;
    if(cur==stop){st.skip++;for(;i<s1;i++){lab[i]=cur;len[i]=j-i+1;}continue;}
    st.sweeps++;ll w=0;
    for(;i<s1;i++){int k=j-i+1;
      while(cur!=stop&&I.L[b]>=k){cur=lca(cur,I.v[b++]);w++;}
      while(cur!=stop&&a>0&&I.L[a]>=k){cur=lca(cur,I.v[--a]);w++;}
      lab[i]=cur;len[i]=k;}
    st.work+=w;st.mx=max(st.mx,w);}}
mt19937_64 rng(7);
string mutate(const string&t,double r){string o;for(char c:t){double u=(rng()%1000000)/1e6;if(u<r){int z=rng()%10;if(z==0)continue;if(z==1){o+=c;o+="ACGT"[rng()%4];continue;}o+="ACGT"[(code(c)+1+rng()%3)%4];}else o+=c;}return o;}
string rnd(int n){string s(n,'A');for(char&c:s)c="ACGT"[rng()%4];return s;}
void randtree(int leaves,int inner){int n=leaves+inner;par.assign(n,0);dep.assign(n,0);/* node0 root; inner 1..inner-1; leaves after */for(int i=1;i<n;i++){par[i]=rng()%min(i,inner);dep[i]=dep[par[i]]+1;}}
int main(int c,char**v){
 if(string(v[1])=="test"){B=3;ll cases=0,bad=0;Stat st,st2;for(int it=0;it<300;it++){S=6+rng()%12;int kmin=2+rng()%4,inner=1+rng()%5,leaves=2+rng()%7;randtree(leaves,inner);
   string base=rnd(20+rng()%60);vector<pair<string,int>>q;for(int i=0;i<leaves;i++){string t;int cp=1+rng()%3;while(cp--)t+=mutate(base,.03*(rng()%4))+rnd(rng()%20);q.push_back({t,inner+i});}
   Idx I=build(q,true);string Q=mutate(q[rng()%leaves].first,.08)+rnd(15)+mutate(base,.05);vector<uint32_t>p;vector<uint8_t>l;ms(I,Q,true,p,l);auto vm=prime(I,kmin);
   vector<int>a,al,b,bl;longest(I,&vm,kmin,p,l,a,al,st);longest(I,nullptr,kmin,p,l,b,bl,st2);
   for(size_t i=0;i<Q.size();i++){int tl=-1,tn=0;for(int k=min<ll>(S,Q.size()-i);k>=kmin&&tl<0;k--){string y=Q.substr(i,k);for(auto&pr:q)if(pr.first.find(y)!=string::npos||rc(pr.first).find(y)!=string::npos)tl=tl<0?pr.second:lca(tl,pr.second),tn=k;}
     cases++;if(a[i]!=tl||al[i]!=tn||b[i]!=tl||bl[i]!=tn)bad++;}}
  printf("cases %lld wrong %lld sweeps %lld skipped %lld\n",cases,bad,st.sweeps,st.skip);return bad!=0;}
 // measure: file|sat rate kmin
 S=63;B=2;double rate=atof(v[2]);vector<pair<string,int>>q;string mode=v[1];
 if(mode=="sat"){string mono=rnd(171);int n=6;par={0,0,0};dep={0,1,1};for(int i=0;i<n;i++){par.push_back(1+i%2);dep.push_back(2);string t=rnd(700000);string hor;string own=mutate(mono,.1);for(int r=0;r<12;r++)hor+=mutate(own,.15);while(t.size()<1700000)t+=mutate(hor,.01);t+=rnd(300000);q.push_back({t,3+i});}}
 else{ifstream f(mode);string ln,t;vector<string>sq;while(getline(f,ln)){if(ln[0]=='>'){if(t.size())sq.push_back(t);t="";}else for(char ch:ln)if(code(ch)>=0)t+=ch&~32;}if(t.size())sq.push_back(t);
  int n=min<size_t>(sq.size(),60);par={0,0,0,0,0};dep={0,1,1,1,1};for(int i=0;i<n;i++){par.push_back(1+i%4);dep.push_back(2);q.push_back({sq[i],5+i});}}
 Idx I=build(q,false);ll bases=0;for(auto&x:q)bases+=x.first.size();printf("%s rate %.3f: seqs %zu bases %lld s-mers %zu\n",mode.c_str(),rate,q.size(),bases,I.x.size());
 vector<string>Q;for(auto&x:q)Q.push_back(mutate(x.first,rate));
 for(int kmin:{31,21}){auto vm=prime(I,kmin);auto vk=vm;ll same=0;for(size_t i=0;i<vm.size();i++)same+=vm[i]==I.v[i];
  vector<int> ks={63,47,31};if(kmin==21)ks.push_back(21);vector<vector<uint8_t>>V;for(int k:ks)V.push_back(prime(I,k));
  Stat A,C;ll n=0,sl=0,sa=0,s63=0,smin=0,nov=0;for(size_t z=0;z<Q.size();z++){vector<uint32_t>p;vector<uint8_t>l;ms(I,Q[z],false,p,l);vector<int>a,al,b,bl;longest(I,&vm,kmin,p,l,a,al,A);longest(I,nullptr,kmin,p,l,b,bl,C);
   int first=q[0].second;for(ll i=0;i+kmin<=(ll)Q[z].size();i++){n++;assert(a[i]==b[i]);if(a[i]<0)nov++;sa+=a[i]>=first;for(size_t t=0;t<ks.size();t++){ll j=i+ks[t]-1;if(j<(ll)p.size()&&l[j]>=ks[t]){sl+=V[t][p[j]]>=first;break;}}
    ll j=i+62;if(j<(ll)p.size()&&l[j]>=63)s63+=I.v[p[j]]>=first;j=i+kmin-1;if(l[j]>=kmin)smin+=vm[p[j]]>=first;}}
  printf(" kmin %d: same label at s and kmin %.2f%% | specific: k63 %.2f k%d %.2f list %.2f longest %.2f | novel %.2f\n",kmin,100.*same/vm.size(),100.*s63/n,kmin,100.*smin/n,100.*sl/n,100.*sa/n,100.*nov/n);
  printf("   with stop: skipped %lld sweeps %lld entries/base %.4f max %lld | without: sweeps %lld entries/base %.4f max %lld\n",A.skip,A.sweeps,(double)A.work/n,A.mx,C.sweeps,(double)C.work/n,C.mx);}
}
