// 같은 원 n개로 단위 정사각형 덮기: 중심 상자 분기한정 + 시험점 전파 (탐색기 3판, 부동소수)
// 처음: 서로 2rb 보다 먼 9개 점(꼭짓점, 변 중점, 중심)은 서로 다른 원이 덮어야 하므로 원 0..8 에 고정 배정.
// 나머지 원(n-9개)은 상자 [0,1]^2 에서 시작. (중심은 정사각형 안으로 투영해도 덮는 영역이 줄지 않으므로 WLOG)
// 마디: 원마다 상자 B_i 와 배정 점 목록 P_i. 중심 영역 K_i = B_i ∩ ⋂ D(p,rb).
// 전파: 시험점 q 를 받을 수 있는 원(K_i ∩ D(q) ≠ ∅)이 없으면 가지치기, 하나면 그 원에 배정하고 상자를 K_i ∩ D(q) 의 외접 상자로 줄임.
// 분기: 가장 큰 상자를 긴 변 방향으로 이등분.
// 수용: 모든 상자가 C* (정사각형 대칭 8개 중 하나) 의 대응 중심 ± delta 상자 안.
// 사용: cover3 n rb cstar.txt delta L0 Lmax out.tree [maxnodes] [sub] [nsub]
#include <bits/stdc++.h>
using namespace std;
typedef long long ll; typedef array<double,2> V2;
int n,L0,Lmax,LM; double rb,rb2,delta;
vector<V2> cstar[8];
FILE*out; double frac=0; long long nodes=0,accepts=0,prunes=0,fails=0,maxnodes=LLONG_MAX; double maxw_fail=0;
struct Pt{ll X,Y;};
inline double cx(const Pt&p){return ldexp((double)p.X,-LM);} inline double cy(const Pt&p){return ldexp((double)p.Y,-LM);}
const double TOL=1e-12;
struct Grp{ double b[4]; vector<Pt> P; };
static inline bool inK(const Grp&g,double x,double y,double qx=0,double qy=0,bool useq=false){
  if(x<g.b[0]-TOL||x>g.b[1]+TOL||y<g.b[2]-TOL||y>g.b[3]+TOL) return false;
  for(auto&p:g.P){double dx=x-cx(p),dy=y-cy(p); if(dx*dx+dy*dy>rb2+TOL) return false;}
  if(useq){double dx=x-qx,dy=y-qy; if(dx*dx+dy*dy>rb2+TOL) return false;}
  return true;}
static void ccint(double ax,double ay,double bx,double by,vector<V2>&o){
  double dx=bx-ax,dy=by-ay,d2=dx*dx+dy*dy; if(d2>4*rb2||d2==0) return;
  double h=sqrt(max(0.0,rb2/d2-0.25)),mx=(ax+bx)/2,my=(ay+by)/2; o.push_back({mx-h*dy,my+h*dx}); o.push_back({mx+h*dy,my-h*dx});}
static void circ_c(double px,double py,const double b[4],vector<V2>&o){
  o.push_back({px+rb,py});o.push_back({px-rb,py});o.push_back({px,py+rb});o.push_back({px,py-rb});
  for(int k=0;k<2;k++){double x=b[k],d=rb2-(x-px)*(x-px); if(d>=0){double s=sqrt(d); o.push_back({x,py+s}); o.push_back({x,py-s});}}
  for(int k=2;k<4;k++){double y=b[k],d=rb2-(y-py)*(y-py); if(d>=0){double s=sqrt(d); o.push_back({px+s,y}); o.push_back({px-s,y});}}
}
// K (∩ D(q) 선택) 의 극점 후보
static void cands(const Grp&g,vector<V2>&o,bool useq,double qx,double qy){
  for(int i=0;i<2;i++)for(int j=2;j<4;j++) o.push_back({g.b[i],g.b[j]});
  int m=g.P.size();
  for(int a=0;a<m;a++){double ax=cx(g.P[a]),ay=cy(g.P[a]); circ_c(ax,ay,g.b,o); for(int c=a+1;c<m;c++) ccint(ax,ay,cx(g.P[c]),cy(g.P[c]),o); if(useq) ccint(ax,ay,qx,qy,o);}
  if(useq) circ_c(qx,qy,g.b,o);
}
static inline double boxdist2(const Grp&g,double qx,double qy){double x=min(max(qx,g.b[0]),g.b[1]),y=min(max(qy,g.b[2]),g.b[3]); return (x-qx)*(x-qx)+(y-qy)*(y-qy);}
static inline double boxfar2(const Grp&g,double qx,double qy){double dx=max(fabs(qx-g.b[0]),fabs(qx-g.b[1])),dy=max(fabs(qy-g.b[2]),fabs(qy-g.b[3])); return dx*dx+dy*dy;}
static bool compat(const Grp&g,double qx,double qy){
  if(boxdist2(g,qx,qy)>rb2+TOL) return false;
  vector<V2> o; o.reserve(64); cands(g,o,true,qx,qy);
  for(auto&v:o) if(inK(g,v[0],v[1],qx,qy,true)) return true;
  return false;}
static bool contained(const Grp&g,double qx,double qy){
  if(boxfar2(g,qx,qy)<=rb2-TOL) return true;
  if(boxdist2(g,qx,qy)>rb2) return false;
  vector<V2> o; o.reserve(64); cands(g,o,false,0,0);
  for(auto&p:g.P){double px=cx(p),py=cy(p),dx=px-qx,dy=py-qy,d=sqrt(dx*dx+dy*dy); if(d>0) o.push_back({px+rb*dx/d,py+rb*dy/d});}
  for(auto&v:o){ if(!inK(g,v[0],v[1])) continue; double dx=v[0]-qx,dy=v[1]-qy; if(dx*dx+dy*dy>rb2-TOL) return false;}
  return true;
}
static bool shrink(Grp&g){
  vector<V2> o; o.reserve(64); cands(g,o,false,0,0);
  double nb[4]={1e9,-1e9,1e9,-1e9}; bool any=false;
  for(auto&v:o){ if(!inK(g,v[0],v[1])) continue; any=true; nb[0]=min(nb[0],v[0]);nb[1]=max(nb[1],v[0]);nb[2]=min(nb[2],v[1]);nb[3]=max(nb[3],v[1]);}
  if(!any) return false;
  g.b[0]=max(g.b[0],nb[0]-1e-13);g.b[1]=min(g.b[1],nb[1]+1e-13);g.b[2]=max(g.b[2],nb[2]-1e-13);g.b[3]=min(g.b[3],nb[3]+1e-13);
  vector<Pt> np; for(auto&p:g.P){ if(boxfar2(g,cx(p),cy(p))>rb2-1e-13) np.push_back(p);} g.P=np;
  return true;
}
static int accepted(const vector<Grp>&G){
  for(int s=0;s<8;s++){vector<int> used(n,0); bool ok=true;
    for(int i=0;i<n&&ok;i++){int f=-1; for(int j=0;j<n;j++){auto&c=cstar[s][j];
        if(G[i].b[0]>=c[0]-delta&&G[i].b[1]<=c[0]+delta&&G[i].b[2]>=c[1]-delta&&G[i].b[3]<=c[1]+delta){f=j;break;}}
      if(f<0||used[f]) ok=false; else used[f]=1;}
    if(ok) return s;}
  return -1;
}
static vector<Pt> gridpts(int L){vector<Pt> v; ll s=1LL<<(LM-L),m=1LL<<L; for(ll i=0;i<=m;i++)for(ll j=0;j<=m;j++){ if(L>L0&&(i%2==0)&&(j%2==0)) continue; v.push_back({i*s,j*s});} return v;}
static double spacing(int L){return ldexp(1.0,-L);}
static double maxw(const vector<Grp>&G,int*gi=nullptr,int*ax=nullptr){double w=-1; for(int i=0;i<n;i++) for(int a=0;a<2;a++){double d=G[i].b[2*a+1]-G[i].b[2*a]; if(d>w){w=d; if(gi)*gi=i; if(ax)*ax=a;}} return w;}

static double phibox(const vector<Grp>&G,double qx,double qy){double m=1e9; for(int i=0;i<n;i++) m=min(m,boxdist2(G[i],qx,qy)); return m;}
static vector<Pt> WIT; static void addwit(Pt q){ for(auto&w:WIT) if(w.X==q.X&&w.Y==q.Y) return; WIT.push_back(q); if(WIT.size()>256) WIT.erase(WIT.begin()); }
static Pt zoom(const vector<Grp>&G,int level){
  ll m=1LL<<level, st=1LL<<(LM-level); vector<pair<double,Pt>> v;
  for(ll i=0;i<=m;i++)for(ll j=0;j<=m;j++){Pt q={i*st,j*st}; v.push_back({phibox(G,cx(q),cy(q)),q});}
  int k=min<int>(16,v.size()); partial_sort(v.begin(),v.begin()+k,v.end(),[](auto&a,auto&b){return a.first>b.first;});
  Pt best=v[0].second; double bv=v[0].first; ll F=1LL<<LM;
  for(int t=0;t<k;t++){ Pt q=v[t].second; double f=v[t].first; ll s=st;
    while(s>=1){ bool imp=false; for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++){ if(!dx&&!dy) continue; ll X=q.X+dx*s,Y=q.Y+dy*s; if(X<0||Y<0||X>F||Y>F) continue; double g=phibox(G,cx({X,Y}),cy({X,Y})); if(g>f){f=g;q={X,Y};imp=true;}}
      if(!imp) s/=2; }
    if(f>bv){bv=f;best=q;} }
  return best;
}
double REF=1.0; int ZMAX=3;
int NPART=1,IPART=0,SPLITD=-1; long long splitcnt=0;
void search(vector<Grp> G,vector<Pt> cand,int level,int depth){
  if(depth==SPLITD){ long long c=splitcnt++; if(c%NPART!=IPART){ frac+=ldexp(1.0,-depth); fprintf(out,"K\n"); return; } }
  nodes++;
  static int dd=0; if(getenv("DUMPDEEP")&&depth>=atoi(getenv("DUMPDEEP"))&&dd<1){dd++; for(int i=0;i<n;i++) fprintf(stderr,"  deep %d %.6f %.6f %.6f %.6f np %zu\n",i,G[i].b[0],G[i].b[1],G[i].b[2],G[i].b[3],G[i].P.size());}
  if(nodes%20000==0) fprintf(stderr,"frac %.6g nodes %lld acc %lld prune %lld fail %lld depth %d lvl %d w %.4f\n",frac,nodes,accepts,prunes,fails,depth,level,maxw(G)); if(getenv("DUMPPROG")) for(int i=0;i<n;i++) fprintf(stderr,"  prog %d %.7f %.7f %.7f %.7f np %zu\n",i,G[i].b[0],G[i].b[1],G[i].b[2],G[i].b[3],G[i].P.size());
  int zc=0;
  while(true){
    // 전파 고정점
    bool changed=true;
    while(changed){ changed=false; vector<Pt> keep; keep.reserve(cand.size());
      for(auto&q:cand){ double qx=cx(q),qy=cy(q); bool sat=false; int cnt=0,last=-1;
        for(int g=0;g<n;g++){ if(contained(G[g],qx,qy)){sat=true;break;} }
        if(sat) continue;
        for(int g=0;g<n;g++) if(compat(G[g],qx,qy)){cnt++;last=g; if(cnt>1) break;}
        if(cnt==0){frac+=ldexp(1.0,-depth); prunes++; addwit(q); fprintf(out,"P %lld %lld\n",q.X,q.Y); return;}
        if(cnt==1){ fprintf(out,"F1 %lld %lld %d\n",q.X,q.Y,last); G[last].P.push_back(q); if(!shrink(G[last])){frac+=ldexp(1.0,-depth); prunes++; fprintf(out,"E %d\n",last); return;} changed=true; continue; }
        keep.push_back(q);}
      cand.swap(keep);}
    { double best=-1; Pt bq{0,0}; for(auto&w:WIT){ double f=phibox(G,cx(w),cy(w)); if(f>best){best=f;bq=w;} }
      if(best>rb2+1e-12){ frac+=ldexp(1.0,-depth); prunes++; fprintf(out,"P %lld %lld\n",bq.X,bq.Y); return; } }
    int s=accepted(G);
    if(s<0 && getenv("ZOOM") && zc<ZMAX){ zc++; Pt q=zoom(G,7); double qx=cx(q),qy=cy(q); bool sat=false,known=false; for(auto&c:cand) if(c.X==q.X&&c.Y==q.Y) known=true;
      for(int g=0;g<n&&!sat;g++) if(contained(G[g],qx,qy)) sat=true;
      if(!sat&&!known){ cand.push_back(q); fprintf(out,"Z %lld %lld\n",q.X,q.Y); continue; } }
    if(s>=0){frac+=ldexp(1.0,-depth); accepts++; fprintf(out,"A %d\n",s); return;}
    int gi,ax; double w=maxw(G,&gi,&ax);
    if(level<Lmax && (cand.empty() || spacing(level)>REF*w)){ level++; vector<Pt> np=gridpts(level); cand.insert(cand.end(),np.begin(),np.end()); fprintf(out,"L %d\n",level); continue; }
    if(nodes>maxnodes || w<1e-4){frac+=ldexp(1.0,-depth); fails++; maxw_fail=max(maxw_fail,w); fprintf(out,"X\n"); if(getenv("DUMPX")&&fails<3){for(int i=0;i<n;i++) fprintf(stderr,"  box %d %.6f %.6f %.6f %.6f\n",i,G[i].b[0],G[i].b[1],G[i].b[2],G[i].b[3]);} return;}
    double mid=(G[gi].b[2*ax]+G[gi].b[2*ax+1])/2;
    fprintf(out,"S %d %d %.17g\n",gi,ax,mid);
    for(int h=0;h<2;h++){ vector<Grp> H=G; if(h==0) H[gi].b[2*ax+1]=mid; else H[gi].b[2*ax]=mid;
      if(shrink(H[gi])) search(H,cand,level,depth+1); else {frac+=ldexp(1.0,-depth-1); prunes++; fprintf(out,"E %d\n",gi);} }
    return;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]); rb=atof(argv[2]); rb2=rb*rb; delta=atof(argv[4]); L0=atoi(argv[5]); Lmax=atoi(argv[6]); LM=30;
  if(argc>8) maxnodes=atoll(argv[8]);
  if(getenv("REF")) REF=atof(getenv("REF")); if(getenv("ZMAX")) ZMAX=atoi(getenv("ZMAX")); if(getenv("NPART")){NPART=atoi(getenv("NPART"));IPART=atoi(getenv("IPART"));SPLITD=atoi(getenv("SPLITD"));}
  FILE*f=fopen(argv[3],"r"); vector<V2> c(n); for(int i=0;i<n;i++) if(fscanf(f,"%lf %lf",&c[i][0],&c[i][1])!=2) return 1;
  for(int s=0;s<8;s++){cstar[s].resize(n); for(int i=0;i<n;i++){double x=c[i][0],y=c[i][1]; if(s&4) swap(x,y); if(s&1) x=1-x; if(s&2) y=1-y; cstar[s][i]={x,y};}}
  out=fopen(argv[7],"w"); fprintf(out,"H %d %.17g %d %d %.17g\n",n,rb,L0,Lmax,delta);
  vector<Grp> G(n); ll H=1LL<<(LM-1), F=1LL<<LM; Pt nine[9]={{0,0},{H,0},{F,0},{0,H},{H,H},{F,H},{0,F},{H,F},{F,F}};
  for(int i=0;i<n;i++){G[i].b[0]=0;G[i].b[1]=1;G[i].b[2]=0;G[i].b[3]=1; if(i<9){G[i].P={nine[i]}; shrink(G[i]);}}
  if(getenv("STARTBOX")){FILE*sb=fopen(getenv("STARTBOX"),"r"); for(int i=0;i<n;i++){int id; double a,b2,c2,d2; char w[16]; if(fscanf(sb,"%s %d %lf %lf %lf %lf %*s %*s",w,&id,&a,&b2,&c2,&d2)!=6) return 2; G[i].b[0]=a;G[i].b[1]=b2;G[i].b[2]=c2;G[i].b[3]=d2;G[i].P.clear();} maxnodes=50;}
  search(G,gridpts(L0),L0,0);
  fclose(out); fprintf(stderr,"DONE nodes %lld accepts %lld prunes %lld fails %lld maxw_fail %.3g\n",nodes,accepts,prunes,fails,maxw_fail);
}
