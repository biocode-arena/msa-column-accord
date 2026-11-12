#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <unordered_map>
#include <vector>
#include <omp.h>
#include "matrices.h"

using namespace std;
static const float NEG = -1e30f;
#ifndef LOG_TABLE_BITS
#define LOG_TABLE_BITS 10
#endif
static const int LOG_RESOLUTION=1<<LOG_TABLE_BITS;
static const int LOG_TABLE_SIZE=16*LOG_RESOLUTION+2;
static const double DENSE_CELLS = 100000000.0;
static chrono::steady_clock::time_point started;
static double runtime_budget=480;
double elapsed_seconds(){return chrono::duration<double>(chrono::steady_clock::now()-started).count();}
static const string alphabet="ARNDCQEGHILKMFPSTWYV";
static const int b62[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};

float envf(const char *key,float d) {const char *v=getenv(key);return v?atof(v):d;}
int envi(const char *key,int d) {const char *v=getenv(key);return v?atoi(v):d;}
struct Options {
    float temperature=envf("ALIGN_TEMP",1.0f);
    float gapopen=envf("ALIGN_GO",11.0f), gapextend=envf("ALIGN_GE",0.8f);
    float termopen=envf("ALIGN_TO",2.0f), termextend=envf("ALIGN_TE",0.1f);
    float cutoff=envf("ALIGN_CUTOFF",0.005f);
    float shift=envf("ALIGN_SHIFT",0.0f);
    float matchcut=envf("ALIGN_MC",0.0f);
    float longopen=envf("ALIGN_LGO",0.0f),longextend=envf("ALIGN_LGE",0.1f);
    float matrixpower=envf("ALIGN_POWER",1.8f);
    float weightpower=envf("ALIGN_WEIGHT",0.5f);
    float posteriorpower=envf("ALIGN_PP",0.75f);
    float profilegap=envf("ALIGN_PGO",0.05f);
    float profileextend=envf("ALIGN_PGE",0.0f);
    float profilemix=envf("ALIGN_PMIX",0.0f);
    float profileshift=envf("ALIGN_PSHIFT",0.0f);
    float consweight=envf("ALIGN_CWEIGHT",2.0f);
    float consmax=envf("ALIGN_CMAX",0.0f);
    int matrix=envi("ALIGN_MATRIX",62);
    int ensemble=envi("ALIGN_ENSEMBLE",5);
    float structure=envf("ALIGN_SS",0.0f);
    float structureconfidence=envf("ALIGN_SSC",4.0f);
    int sparseprofile=envi("ALIGN_SPARSE_PROFILE",0);
    int gapstyle=envi("ALIGN_GAP_STYLE",0);
    int refineorder=envi("ALIGN_REFINE_ORDER",1);
    int canonical=envi("ALIGN_SORT",0);
    int rebuildtree=envi("ALIGN_REBUILD_TREE",0);
    float reprofile=envf("ALIGN_REPROFILE",0.0f);
    float profileprior=envf("ALIGN_PROFILE_PRIOR",2.0f);
    int profileneighbors=envi("ALIGN_PROFILE_NEIGHBORS",6);
    float pairbudget=envf("ALIGN_PAIR_BUDGET",8e9f);
    int consistency=envi("ALIGN_CONS",2), refinement=envi("ALIGN_REFINE",60);
    int intermediates=envi("ALIGN_INTER",32);
    bool verbose=envi("ALIGN_VERBOSE",0);
} opt;
struct Seq {string name,seq;vector<int> code;vector<array<float,3>> ss;vector<array<float,21>> profile;};
vector<Seq> seqs;
int N;
int rowlimit=128;
bool reduced_pairs=false;
bool profiles_ready=false;
float logtab[LOG_TABLE_SIZE];
float subst[21][21];

// Convert the published rounded log-odds table to a reversible
// transition kernel. Optional powers interpolate evolutionary distances.
void init_substitution(float subst[21][21],int matrix,float power) {
    for(int i=0;i<21;i++)for(int j=0;j<21;j++)subst[i][j]=(i<20&&j<20)?b62[i][j]:-0.5f;
    if(matrix==45)for(int i=0;i<20;i++)for(int j=0;j<20;j++)subst[i][j]=b45[i][j]*(2.0f/3.0f);
    if(matrix==250){
        int k=0;
        for(int i=0;i<20;i++)for(int j=0;j<=i;j++)subst[i][j]=subst[j][i]=gonnet_lower[k++]*(0.02302585093/0.34657359028);
    }
    if(power<=0)return;
    double bg[20]={.074,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.073};
    double total=accumulate(bg,bg+20,0.0);for(double &v:bg)v/=total;
    double q[20][20],balance[20];fill(balance,balance+20,1.0);
    for(int i=0;i<20;i++)for(int j=0;j<20;j++)q[i][j]=bg[i]*bg[j]*exp(subst[i][j]*0.34657359028);
    for(int it=0;it<100;it++) {
        double target[20];
        for(int i=0;i<20;i++){
            double r=0;for(int j=0;j<20;j++)r+=q[i][j]*balance[j];
            target[i]=sqrt(balance[i]*bg[i]/r);
        }
        copy(target,target+20,balance);
    }
    double kernel[20][20],result[20][20]={};
    for(int i=0;i<20;i++)for(int j=0;j<20;j++)kernel[i][j]=q[i][j]*balance[i]*balance[j]/bg[i];
    for(int i=0;i<20;i++)result[i][i]=1;
    int whole=floor(power);double frac=power-whole;
    for(int k=0;k<=whole;k++){
        double product[20][20]={};
        for(int i=0;i<20;i++)for(int j=0;j<20;j++)for(int t=0;t<20;t++)product[i][j]+=result[i][t]*kernel[t][j];
        if(k<whole)memcpy(result,product,sizeof result);
        else for(int i=0;i<20;i++)for(int j=0;j<20;j++)result[i][j]=(1-frac)*result[i][j]+frac*product[i][j];
    }
    for(int i=0;i<20;i++)for(int j=0;j<20;j++)subst[i][j]=log(max(result[i][j]/bg[j],1e-12))/0.34657359028;
}

struct Model {
    float scores[21][21];
    float go,ge,to,te,lgo,lge,temp,shift;
};
vector<Model> models;
void prepare_models() {
    init_substitution(subst,opt.matrix,opt.matrixpower);
    Model m;
    memcpy(m.scores,subst,sizeof subst);
    m.go=opt.gapopen;m.ge=opt.gapextend;m.to=opt.termopen;m.te=opt.termextend;
    m.lgo=opt.longopen;m.lge=opt.longextend;m.temp=opt.temperature;m.shift=opt.shift;
    models.push_back(m);
    if(opt.ensemble==1||opt.ensemble==3||opt.ensemble>=5){
        Model second=m,third=m;
        init_substitution(second.scores,45,1.2f);
        init_substitution(third.scores,250,1.0f);
        if(opt.ensemble==3||opt.ensemble>=5){second.go*=.8f;third.go*=1.2f;}
        if(opt.ensemble==5||opt.ensemble==7){second.lgo=22;second.lge=.08f;}
        if(opt.ensemble==6||opt.ensemble==7){third.lgo=26;third.lge=.08f;}
        models.push_back(second);models.push_back(third);
    }
    if(opt.ensemble==2){
        Model second=m,third=m;second.go*=.8f;third.go*=1.2f;
        second.ge*=.8f;third.ge*=1.2f;
        models.push_back(second);models.push_back(third);
    }
    if(opt.ensemble==4){
        Model second=m;second.lgo=22;second.lge=.08;second.ge=1.2;
        models.push_back(second);
    }
}
inline float ladd(float x,float y) {
    if(x<y) swap(x,y);
    float d=x-y;
    if(d>=16.0f) return x;
    float z=d*LOG_RESOLUTION;int k=(int)z;
    return x+logtab[k]+(z-k)*(logtab[k+1]-logtab[k]);
}
inline float ladd3(float x,float y,float z){return ladd(ladd(x,y),z);}
struct Entry {int j;float p;};
struct Sparse {
    int n=0,m=0; vector<int> off;vector<Entry> e;
    Sparse()=default;
    Sparse(int a,int b):n(a),m(b),off(a+2,0){}
    Sparse transpose() const {
        Sparse t(m,n);
        for(auto &x:e) ++t.off[x.j+1];
        for(int i=1;i<=m+1;i++) t.off[i]+=t.off[i-1];
        t.e.resize(e.size()); auto cursor=t.off;
        for(int i=1;i<=n;i++)for(int z=off[i];z<off[i+1];z++)
            t.e[cursor[e[z].j]++]={i,e[z].p};
        return t;
    }
};
void limit_row(vector<Entry> &row){
    if((int)row.size()>rowlimit){
        nth_element(row.begin(),row.begin()+rowlimit,row.end(),[](const Entry &a,const Entry &b){return a.p>b.p||(a.p==b.p&&a.j<b.j);});
        row.resize(rowlimit);
    }
    sort(row.begin(),row.end(),[](const Entry &a,const Entry &b){return a.j<b.j;});
}
vector<Sparse> posterior;
vector<vector<float>> similarity;
vector<float> seqweight;

void compute_weights() {
    seqweight.assign(N,1.0f);
    if(opt.weightpower==0||N<3)return;
    vector<vector<int>> members(N);vector<bool> live(N,true);
    vector<vector<float>> sim=similarity;
    vector<float> heights(N,0);seqweight.assign(N,0.0f);
    for(int a=0;a<N;a++)members[a]={a};
    for(int step=1;step<N;step++){
        float best=-1;int a=-1,b=-1;
        for(int i=0;i<N;i++)if(live[i])for(int j=i+1;j<N;j++)if(live[j]&&sim[i][j]>best){best=sim[i][j];a=i;b=j;}
        float h=max(heights[a],max(heights[b],(1-best)*.5f));
        for(int i:members[a])seqweight[i]+=(h-heights[a])/members[a].size();
        for(int i:members[b])seqweight[i]+=(h-heights[b])/members[b].size();
        float na=members[a].size(),nb=members[b].size();
        for(int k=0;k<N;k++)if(live[k]&&k!=a&&k!=b)sim[a][k]=sim[k][a]=(na*sim[a][k]+nb*sim[b][k])/(na+nb);
        heights[a]=h;members[a].insert(members[a].end(),members[b].begin(),members[b].end());live[b]=false;
    }
    float sum=0;
    for(float &v:seqweight){v=pow(max(v,0.0001f),opt.weightpower);sum+=v;}
    for(float &v:seqweight)v=v*N/sum;
}

vector<Seq> read_fasta(const string &path) {
    ifstream f(path);if(!f)throw runtime_error("cannot open input");
    vector<Seq> s;string line;
    while(getline(f,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        size_t first=line.find_first_not_of(" \t\r");
        if(first==string::npos)continue;
        if(line[first]=='>'){
            string name=line.substr(first+1);
            if(name.find_first_not_of(" \t")==string::npos)throw runtime_error("empty FASTA name");
            s.push_back({name,"",{}, {}, {}});
        } else {
            if(s.empty())throw runtime_error("sequence before FASTA header");
            for(unsigned char c:line)if(!isspace(c)&&string("-~.+#").find(c)==string::npos){
                char a=toupper(c);s.back().seq+=a;
                auto q=alphabet.find(a);
                if(a=='U')q=4;
                if(a=='O')q=11;
                s.back().code.push_back(q==string::npos?20:(int)q);
            }
        }
    }
    if(s.empty())throw runtime_error("empty input");
    return s;
}

void prepare_features(){
    // Local helix, strand and turn propensities. This optional weak
    // contextual feature uses no external predictor or learned weights.
    static const float cf[21][3]={
    {1.42,.83,.66},{.98,.93,.95},{.67,.89,1.56},{1.01,.54,1.46},
    {.70,1.19,1.19},{1.11,1.10,.98},{1.51,.37,.74},{.57,.75,1.56},
    {1.00,.87,.95},{1.08,1.60,.47},{1.21,1.30,.59},{1.16,.74,1.01},
    {1.45,1.05,.60},{1.13,1.38,.60},{.57,.55,1.52},{.77,.75,1.43},
    {.83,1.19,.96},{1.08,1.37,.96},{.69,1.47,1.14},{1.06,1.70,.50},{1,1,1}};
    for(auto &s:seqs){
        int n=s.code.size();s.ss.resize(n);
        for(int i=0;i<n;i++){
            float sum=0;
            for(int k=0;k<3;k++){
                int radius=k==0?3:(k==1?2:1);float value=0,weight=0;
                for(int d=-radius;d<=radius;d++)if(i+d>=0&&i+d<n){
                    float w=radius+1-abs(d);value+=w*cf[s.code[i+d]][k];weight+=w;
                }
                float prior=k==0?.35f:(k==1?.25f:.4f);
                s.ss[i][k]=prior*exp(opt.structureconfidence*(value/weight-1));sum+=s.ss[i][k];
            }
            for(float &p:s.ss[i])p/=sum;
        }
    }
}

vector<pair<int,int>> choose_pair_jobs(int threads){
    vector<pair<int,int>> jobs;
    double totalcells=0,totalres=0,maxcells=0;
    for(const Seq &s:seqs)totalres+=s.seq.size();
    rowlimit=min(128,max(2,(int)(1.7e9/max(1.0,8.0*N*totalres))));
    if((4.0+8.0*rowlimit)*N*totalres>4.5e9)opt.consistency=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
        double cells=(double)(seqs[a].seq.size()+1)*(seqs[b].seq.size()+1);
        totalcells+=cells;maxcells=max(maxcells,cells);jobs.push_back({a,b});
    }
    if(totalcells*models.size()>5e9*max(1,threads)/8.0&&models.size()>1){
        models.resize(1);models[0].lgo=26;models[0].lge=.08f;
    }
    if(totalcells>opt.pairbudget*max(1,threads)/8.0&&N>8){
        reduced_pairs=true;
        const int groups[21]={0,2,1,1,5,1,1,0,2,3,3,2,3,4,0,0,0,4,4,3,0};
        vector<vector<int>> words(N,vector<int>(1296,0));
        for(int a=0;a<N;a++){
            int word=0,count=0;
            for(int code:seqs[a].code){word=(word%216)*6+groups[code];if(++count>=4)++words[a][word];}
        }
        vector<vector<float>> sim(N,vector<float>(N));
        for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
            float common=0,na=0,nb=0;
            for(int k=0;k<1296;k++){common+=min(words[a][k],words[b][k]);na+=words[a][k];nb+=words[b][k];}
            sim[a][b]=sim[b][a]=common/max(1.0f,min(na,nb));
        }
        double average=totalres/N;
        int anchors=min(12,max(2,(int)(opt.pairbudget*max(1,threads)/8.0/max(1.0,average*average*N*2))));
        int neighbors=2*anchors;
        vector<bool> selected(N*N,false),used(N,false);
        auto add=[&](int a,int b){if(a!=b)selected[min(a,b)*N+max(a,b)]=true;};
        vector<float> nearest(N,0);
        int central=0;float centrality=-1;
        for(int a=0;a<N;a++){
            float sum=accumulate(sim[a].begin(),sim[a].end(),0.0f);
            if(sum>centrality){centrality=sum;central=a;}
        }
        for(int step=0;step<min(anchors,N);step++){
            int a=central;
            if(step){a=-1;for(int k=0;k<N;k++)if(!used[k]&&(a<0||nearest[k]<nearest[a]))a=k;}
            used[a]=true;
            for(int k=0;k<N;k++){add(a,k);nearest[k]=max(nearest[k],sim[a][k]);}
        }
        for(int a=0;a<N;a++){
            vector<pair<float,int>> order;
            for(int b=0;b<N;b++)if(a!=b)order.push_back({sim[a][b],b});
            sort(order.rbegin(),order.rend());
            for(int k=0;k<min(neighbors,(int)order.size());k++)add(a,order[k].second);
        }
        jobs.clear();
        for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)if(selected[a*N+b])jobs.push_back({a,b});
    }
    // Only the match-state forward matrix is retained. Other
    // stages retain their full thread budget after this phase.
    double workingcells=min(maxcells,DENSE_CELLS);
    int pairthreads=max(1,(int)min<double>(threads,4.5e9/max(1.0,workingcells*4)));
    omp_set_num_threads(pairthreads);
    if(opt.verbose)cerr<<jobs.size()<<" pair jobs, "<<models.size()<<" models, row limit "<<rowlimit<<", "<<pairthreads<<" workers\n";
    return jobs;
}

void make_residue_profiles(){
    #pragma omp parallel for schedule(dynamic,1)
    for(int a=0;a<N;a++){
        Seq &s=seqs[a];s.profile.resize(s.code.size());
        for(int i=0;i<(int)s.code.size();i++)s.profile[i][s.code[i]]=opt.profileprior;
        vector<pair<float,int>> order;
        for(int b=0;b<N;b++)if(a!=b&&similarity[a][b]>.1f&&!posterior[a*N+b].e.empty())order.push_back({similarity[a][b],b});
        sort(order.rbegin(),order.rend());
        if((int)order.size()>opt.profileneighbors)order.resize(opt.profileneighbors);
        float closest=order.empty()?1:order[0].first;
        for(auto [confidence,b]:order){
            float weight=seqweight[b]*(confidence/closest)*(confidence/closest);
            const Sparse &p=posterior[a*N+b];
            for(int i=1;i<=p.n;i++)for(int z=p.off[i];z<p.off[i+1];z++){
                float v=p.e[z].p;
                if(v>.05f)s.profile[i-1][seqs[b].code[p.e[z].j-1]]+=weight*v*v;
            }
        }
        for(auto &column:s.profile){float total=accumulate(column.begin(),column.end(),0.0f);for(float &v:column)v/=total;}
    }
    profiles_ready=true;
}

// Forward/backward partition function for a three-state affine-gap model.
// Scores define a probability distribution over all end-to-end paths.
template<bool LONG> Sparse pair_posterior_model(int a,int b,const Model &model,int beginA=0,int endA=-1,int beginB=0,int endB=-1) {
    const auto &x=seqs[a].code,&y=seqs[b].code;
    if(endA<0)endA=x.size();
    if(endB<0)endB=y.size();
    int n=endA-beginA,m=endB-beginB,w=m+1;
    size_t cells=(size_t)(n+1)*w;
    vector<float> fm(cells,NEG);
    vector<float> px(w,NEG),py(w,NEG),cx(w,NEG),cy(w,NEG);
    vector<float> plx(LONG?w:0,NEG),ply(LONG?w:0,NEG),clx(LONG?w:0,NEG),cly(LONG?w:0,NEG);
    float scale=0.34657359028f/model.temp;
    float go=model.go*scale,ge=model.ge*scale;
    float to=model.to*scale,te=model.te*scale;
    float lgo=model.lgo*scale,lge=model.lge*scale;
    float em[21][21];
    for(int i=0;i<21;i++)for(int j=0;j<21;j++)em[i][j]=(model.scores[i][j]-model.shift)*scale;
    vector<float> profile_emission;
    if(profiles_ready){
        profile_emission.resize((size_t)n*m);
        float odds[21][21];for(int i=0;i<21;i++)for(int j=0;j<21;j++)odds[i][j]=exp(em[i][j]);
        vector<array<float,21>> transformed(m);
        for(int j=0;j<m;j++)for(int aa=0;aa<21;aa++)for(int bb=0;bb<21;bb++)
            transformed[j][aa]+=seqs[b].profile[j+beginB][bb]*odds[aa][bb];
        for(int i=0;i<n;i++)for(int j=0;j<m;j++){
            float value=0;for(int aa=0;aa<21;aa++)value+=seqs[a].profile[i+beginA][aa]*transformed[j][aa];
            profile_emission[(size_t)i*m+j]=log(max(value,1e-10f));
        }
    }
    auto emission=[&](int i,int j){
        float value=profiles_ready?profile_emission[(size_t)i*m+j]:em[x[i+beginA]][y[j+beginB]];
        if(opt.structure>0){
            const auto &u=seqs[a].ss[i+beginA],&v=seqs[b].ss[j+beginB];
            float odds=u[0]*v[0]/.35f+u[1]*v[1]/.25f+u[2]*v[2]/.4f;
            value+=opt.structure*log(odds)/model.temp;
        }
        return value;
    };
    fm[0]=0;
    for(int j=1;j<=m;j++) py[j]=-to-(j-1)*te;
    for(int i=1;i<=n;i++){
        size_t base=(size_t)i*w,prev=base-w;
        cx[0]=-to-(i-1)*te;cy[0]=NEG;
        if constexpr(LONG){clx[0]=cly[0]=NEG;}
        float ogy=i==n?to:go,egy=i==n?te:ge;
        for(int j=1;j<=m;j++){
            size_t p=base+j,q=prev+j-1;
            float emit=emission(i-1,j-1);
            fm[p]=ladd3(fm[q],px[j-1],py[j-1])+emit;
            if constexpr(LONG)fm[p]=ladd3(fm[p],plx[j-1]+emit,ply[j-1]+emit);
            float ogx=j==m?to:go,egx=j==m?te:ge;
            cx[j]=ladd(fm[prev+j]-ogx,px[j]-egx);
            cy[j]=ladd(fm[p-1]-ogy,cy[j-1]-egy);
            if constexpr(LONG){
                clx[j]=j<m?ladd(fm[prev+j]-lgo,plx[j]-lge):NEG;
                cly[j]=i<n?ladd(fm[p-1]-lgo,cly[j-1]-lge):NEG;
            }
        }
        swap(px,cx);swap(py,cy);
        if constexpr(LONG){swap(plx,clx);swap(ply,cly);}
    }
    float total=ladd3(fm.back(),px[m],py[m]);
    vector<float> bm(w,NEG),bx(w,NEG),by(w,NEG),nm(w,NEG),nx(w,NEG),ny(w,NEG);
    vector<float> blx(LONG?w:0,NEG),bly(LONG?w:0,NEG),nlx(LONG?w:0,NEG),nly(LONG?w:0,NEG);
    vector<vector<Entry>> rows(n+1);
    float mass=0;
    for(int i=n;i>=0;i--){
        fill(bm.begin(),bm.end(),NEG);fill(bx.begin(),bx.end(),NEG);fill(by.begin(),by.end(),NEG);
        if constexpr(LONG){fill(blx.begin(),blx.end(),NEG);fill(bly.begin(),bly.end(),NEG);}
        for(int j=m;j>=0;j--){
            if(i==n&&j==m){bm[j]=bx[j]=by[j]=0;}
            else {
                float diag=(i<n&&j<m)?emission(i,j)+nm[j+1]:NEG;
                float ox=(j==0||j==m)?to:go,ex=(j==0||j==m)?te:ge;
                float oy=(i==0||i==n)?to:go,ey=(i==0||i==n)?te:ge;
                float vx=i<n?nx[j]:NEG,vy=j<m?by[j+1]:NEG;
                bm[j]=ladd3(diag,vx-ox,vy-oy);
                bx[j]=ladd(diag,vx-ex);by[j]=ladd(diag,vy-ey);
                if constexpr(LONG){
                    float vlx=(i<n&&j>0&&j<m)?nlx[j]:NEG;
                    float vly=(j<m&&i>0&&i<n)?bly[j+1]:NEG;
                    bm[j]=ladd3(bm[j],vlx-lgo,vly-lgo);
                    blx[j]=ladd(diag,vlx-lge);bly[j]=ladd(diag,vly-lge);
                }
            }
            if(i>0&&j>0){
                float logp=fm[(size_t)i*w+j]+bm[j]-total;
                if(logp>log(opt.cutoff)) {
                    float p=min(1.0f,expf(logp)); rows[i].push_back({j,p});mass+=p;
                }
            }
        }
        swap(bm,nm);swap(bx,nx);swap(by,ny);
        if constexpr(LONG){swap(blx,nlx);swap(bly,nly);}
    }
    Sparse r(n,m);
    for(int i=1;i<=n;i++){
        r.off[i]=r.e.size();limit_row(rows[i]);
        r.e.insert(r.e.end(),rows[i].begin(),rows[i].end());
    }
    r.off[n+1]=r.e.size();
    return r;
}

// Expected accuracy of a monotone pair alignment, normalized by the
// shorter chain so that terminal extensions do not dominate the tree.
float posterior_similarity(const Sparse &r){
    int n=r.n,m=r.m,w=m+1;
    if((size_t)n*m>1000000){
        vector<float> tree(m+1,0);vector<pair<int,float>> updates;
        float best=0;
        for(int i=1;i<=n;i++){
            updates.clear();
            for(int z=r.off[i];z<r.off[i+1];z++){
                int j=r.e[z].j;float v=0;
                for(int t=j-1;t>0;t-=t&-t)v=max(v,tree[t]);
                v+=r.e[z].p;updates.push_back({j,v});best=max(best,v);
            }
            for(auto [j,v]:updates)for(int t=j;t<=m;t+=t&-t)tree[t]=max(tree[t],v);
        }
        return best/max(1,min(n,m));
    }
    vector<float> dp(w,0),np(w,0);
    for(int i=1;i<=n;i++) {
        int k=r.off[i],end=r.off[i+1];np[0]=0;
        for(int j=1;j<=m;j++){
            float p=(k<end&&r.e[k].j==j)?r.e[k++].p:0;
            np[j]=max(max(np[j-1],dp[j]),dp[j-1]+p);
        }
        swap(dp,np);
    }
    return dp[m]/max(1,min(n,m));
}

// Exceptional long pairs are split at an order-consistent chain of
// exact five-residue seeds with positive flanking substitution support.
// An oversized region without anchors supplies no match constraints.
Sparse anchored_posterior(int a,int b){
    const auto &x=seqs[a].code,&y=seqs[b].code;int n=x.size(),m=y.size();
    unordered_map<uint32_t,vector<int>> index;
    auto key=[](const vector<int>&s,int i){uint32_t v=0;for(int k=0;k<5;k++)v=v*21+s[i+k];return v;};
    for(int j=0;j+5<=m;j++){
        auto &positions=index[key(y,j)];if(positions.size()<33)positions.push_back(j);
    }
    struct Seed{int i,j,previous;float value;};
    vector<Seed> seeds={{0,0,-1,0}};vector<int> tree(m+1,0),updates;
    int best=0,step=max(1,n/30000);
    for(int i=0;i+5<=n;i+=step){
        auto found=index.find(key(x,i));if(found==index.end()||found->second.size()>32)continue;
        bool diverse=false;for(int k=1;k<5;k++)if(x[i+k]!=x[i])diverse=true;
        if(!diverse)continue;
        updates.clear();
        for(int j:found->second){
            float support=0;
            for(int d=-8;d<13;d++)if(i+d>=0&&i+d<n&&j+d>=0&&j+d<m){
                int xx=x[i+d],yy=y[j+d];if(xx<20&&yy<20)support+=b62[xx][yy];
            }
            if(support<25)continue;
            int previous=0;
            for(int t=j+2;t>0;t-=t&-t)if(seeds[tree[t]].value>seeds[previous].value)previous=tree[t];
            int k=seeds.size();seeds.push_back({i+3,j+3,previous,seeds[previous].value+support-10});updates.push_back(k);
            if(seeds[k].value>seeds[best].value)best=k;
        }
        for(int k:updates)for(int t=seeds[k].j;t<=m;t+=t&-t)if(seeds[k].value>seeds[tree[t]].value)tree[t]=k;
    }
    vector<pair<int,int>> chain;
    for(int k=best;k;k=seeds[k].previous)chain.push_back({seeds[k].i,seeds[k].j});
    reverse(chain.begin(),chain.end());
    vector<pair<int,int>> anchors={{0,0}};
    for(auto p:chain)if(p.first-anchors.back().first>=32&&p.second-anchors.back().second>=32)anchors.push_back(p);
    anchors.push_back({n+1,m+1});
    vector<vector<Entry>> rows(n+1);
    Model model=models.front();
    for(int k=1;k<(int)anchors.size();k++){
        auto [ai,aj]=anchors[k-1];auto [bi,bj]=anchors[k];
        if((double)(bi-ai)*(bj-aj)<=DENSE_CELLS){
            Sparse part=model.lgo>0?pair_posterior_model<true>(a,b,model,ai,bi-1,aj,bj-1):pair_posterior_model<false>(a,b,model,ai,bi-1,aj,bj-1);
            for(int i=1;i<=part.n;i++)for(int z=part.off[i];z<part.off[i+1];z++)rows[ai+i].push_back({aj+part.e[z].j,part.e[z].p});
        }
        if(bi<=n&&bj<=m)rows[bi].push_back({bj,.95f});
    }
    Sparse result(n,m);
    for(int i=1;i<=n;i++){result.off[i]=result.e.size();result.e.insert(result.e.end(),rows[i].begin(),rows[i].end());}
    result.off[n+1]=result.e.size();
    return result;
}

Sparse pair_posterior(int a,int b){
    if((double)(seqs[a].seq.size()+1)*(seqs[b].seq.size()+1)>DENSE_CELLS){
        Sparse result=anchored_posterior(a,b);
        similarity[a][b]=similarity[b][a]=posterior_similarity(result);return result;
    }
    vector<Sparse> parts;
    for(const Model &model:models)
        parts.push_back(model.lgo>0?pair_posterior_model<true>(a,b,model):pair_posterior_model<false>(a,b,model));
    Sparse result;
    if(parts.size()==1)result=move(parts[0]);
    else{
        result=Sparse(parts[0].n,parts[0].m);vector<float> row(result.m+1);
        for(int i=1;i<=result.n;i++){
            fill(row.begin(),row.end(),0);result.off[i]=result.e.size();
            for(const Sparse &part:parts)for(int z=part.off[i];z<part.off[i+1];z++)row[part.e[z].j]+=part.e[z].p/parts.size();
            for(int j=1;j<=result.m;j++)if(row[j]>=opt.cutoff)result.e.push_back({j,row[j]});
        }
        result.off[result.n+1]=result.e.size();
    }
    similarity[a][b]=similarity[b][a]=posterior_similarity(result);
    return result;
}

Sparse blend_sparse(const Sparse &a,const Sparse &b,float fraction){
    Sparse out(a.n,a.m);vector<Entry> row;
    for(int i=1;i<=a.n;i++){
        out.off[i]=out.e.size();row.clear();
        int x=a.off[i],y=b.off[i];
        while(x<a.off[i+1]||y<b.off[i+1]){
            int aj=x<a.off[i+1]?a.e[x].j:a.m+1,bj=y<b.off[i+1]?b.e[y].j:b.m+1;
            int j=min(aj,bj);float value=0;
            if(aj==j)value+=(1-fraction)*a.e[x++].p;
            if(bj==j)value+=fraction*b.e[y++].p;
            if(value>=opt.cutoff)row.push_back({j,value});
        }
        limit_row(row);out.e.insert(out.e.end(),row.begin(),row.end());
    }
    out.off[out.n+1]=out.e.size();return out;
}

bool relax_posteriors() {
    vector<pair<int,int>> jobs;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)jobs.push_back({i,j});
    vector<Sparse> next(N*N);
    atomic<bool> failed(false);
    #pragma omp parallel for schedule(dynamic,1)
    for(int z=0;z<(int)jobs.size();z++){
        if(failed.load(memory_order_relaxed))continue;
        try{
        int a=jobs[z].first,b=jobs[z].second;
        const Sparse &old=posterior[a*N+b];
        Sparse out(old.n,old.m);
        vector<pair<float,int>> candidates;
        for(int k=0;k<N;k++)if(k!=a&&k!=b&&!posterior[a*N+k].e.empty()&&!posterior[k*N+b].e.empty())
            candidates.push_back({min(similarity[a][k],similarity[b][k]),k});
        sort(candidates.rbegin(),candidates.rend());
        if((int)candidates.size()>opt.intermediates)candidates.resize(opt.intermediates);
        float norm=2.0f;
        for(auto &c:candidates){c.first=seqweight[c.second]*pow(max(c.first,0.01f),opt.consweight);norm+=c.first;}
        vector<float> acc(old.m+1);
        vector<float> strongest(opt.consmax>0?old.m+1:0,0),through(opt.consmax>0?old.m+1:0,0),original(opt.consmax>0?old.m+1:0,0);
        vector<int> touched;vector<Entry> row;
        vector<int> through_touched;
        auto add=[&](int j,float value){if(acc[j]==0)touched.push_back(j);acc[j]+=value;};
        for(int i=1;i<=old.n;i++){
            touched.clear();row.clear();
            for(int t=old.off[i];t<old.off[i+1];t++){
                add(old.e[t].j,2*old.e[t].p);
                if(opt.consmax>0)original[old.e[t].j]=old.e[t].p;
            }
            for(auto [weight,k]:candidates){
                const Sparse &ak=posterior[a*N+k],&kb=posterior[k*N+b];
                through_touched.clear();
                for(int t=ak.off[i];t<ak.off[i+1];t++){
                    auto v=ak.e[t];
                    for(int u=kb.off[v.j];u<kb.off[v.j+1];u++){
                        int j=kb.e[u].j;float value=v.p*kb.e[u].p;
                        if(opt.consmax>0){if(through[j]==0)through_touched.push_back(j);through[j]+=value;}
                        add(j,weight*value);
                    }
                }
                for(int j:through_touched){strongest[j]=max(strongest[j],through[j]);through[j]=0;}
            }
            out.off[i]=out.e.size();
            for(int j:touched){
                float value=acc[j]/norm;
                if(opt.consmax>0){
                    float alternative=candidates.empty()?original[j]:(original[j]+strongest[j])*.5f;
                    value=(1-opt.consmax)*value+opt.consmax*alternative;
                    original[j]=strongest[j]=0;
                }
                if(value>=opt.cutoff)row.push_back({j,min(1.0f,value)});
                acc[j]=0;
            }
            limit_row(row);out.e.insert(out.e.end(),row.begin(),row.end());
        }
        out.off[old.n+1]=out.e.size();
        if(opt.consmax>0){
            vector<float> colsum(old.m+1,0);
            for(int i=1;i<=old.n;i++){
                float sum=0;for(int z=out.off[i];z<out.off[i+1];z++)sum+=out.e[z].p;
                for(int z=out.off[i];z<out.off[i+1];z++){out.e[z].p/=max(1.0f,sum);colsum[out.e[z].j]+=out.e[z].p;}
            }
            for(auto &e:out.e)e.p/=max(1.0f,colsum[e.j]);
        }
        next[b*N+a]=out.transpose();next[a*N+b]=move(out);
        }catch(const bad_alloc&){failed.store(true,memory_order_relaxed);}
    }
    if(failed.load())return false;
    posterior.swap(next);
    return true;
}

struct Profile {
    vector<int> ids;
    vector<vector<int>> rows; // zero means gap, otherwise 1-based residue index
    int length() const{return rows.empty()?0:rows[0].size();}
};
Profile singleton(int a){
    Profile p;p.ids.push_back(a);p.rows.emplace_back(seqs[a].seq.size());
    iota(p.rows[0].begin(),p.rows[0].end(),1);return p;
}

Profile merge_path(const Profile &a,const Profile &b,const vector<uint8_t> &path){
    Profile out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());
    out.rows.resize(out.ids.size());
    for(auto &r:out.rows)r.reserve(path.size());
    int i=0,j=0;
    for(int op:path){
        for(int r=0;r<(int)a.ids.size();r++)out.rows[r].push_back(op==2?0:a.rows[r][i]);
        for(int r=0;r<(int)b.ids.size();r++)out.rows[a.ids.size()+r].push_back(op==1?0:b.rows[r][j]);
        if(op!=2)++i;
        if(op!=1)++j;
    }
    return out;
}

// A sparse weighted-chain form of maximum expected accuracy. It avoids
// a rectangular allocation when profiles contain very large insertions.
Profile sparse_align_profiles(const Profile &a,const Profile &b){
    int n=a.length(),m=b.length();
    struct Node{int i,j,previous;float value;};
    vector<Node> nodes={{0,0,-1,0}};
    vector<int> fenwick(m+1,0),diagonal(n+m+1,0);
    vector<vector<int>> bmap(b.ids.size());
    float wa=0,wb=0;
    for(int id:a.ids)wa+=seqweight[id];
    for(int r=0;r<(int)b.ids.size();r++){
        int id=b.ids[r];wb+=seqweight[id];bmap[r].resize(seqs[id].seq.size()+1);
        for(int j=0;j<m;j++)if(b.rows[r][j])bmap[r][b.rows[r][j]]=j+1;
    }
    float opening=opt.profilegap*wa*wb;
    vector<float> acc(m+1,0);vector<int> touched,updates;
    int best=0;
    auto query=[&](int j){int result=0;for(;j>0;j-=j&-j)if(nodes[fenwick[j]].value>nodes[result].value)result=fenwick[j];return result;};
    for(int i=1;i<=n;i++){
        touched.clear();updates.clear();
        for(int ar=0;ar<(int)a.ids.size();ar++)if(a.rows[ar][i-1]){
            int sa=a.ids[ar],pos=a.rows[ar][i-1];
            for(int br=0;br<(int)b.ids.size();br++){
                int sb=b.ids[br];const Sparse &p=posterior[sa*N+sb];
                float weight=seqweight[sa]*seqweight[sb];
                for(int z=p.off[pos];z<p.off[pos+1];z++){
                    int j=bmap[br][p.e[z].j];
                    if(acc[j]==0)touched.push_back(j);
                    acc[j]+=weight*p.e[z].p;
                }
            }
        }
        sort(touched.begin(),touched.end());
        for(int j:touched){
            int prev=query(j-1),same=diagonal[i-j+m];
            float value=nodes[prev].value-opening;
            if(nodes[same].value>=value){prev=same;value=nodes[same].value;}
            int k=nodes.size();nodes.push_back({i,j,prev,value+acc[j]});updates.push_back(k);acc[j]=0;
            if(nodes[k].value>nodes[best].value)best=k;
        }
        for(int k:updates){
            int j=nodes[k].j,d=i-j+m;
            if(nodes[k].value>nodes[diagonal[d]].value)diagonal[d]=k;
            for(;j<=m;j+=j&-j)if(nodes[k].value>nodes[fenwick[j]].value)fenwick[j]=k;
        }
    }
    vector<pair<int,int>> matches;
    for(int k=best;k;k=nodes[k].previous)matches.push_back({nodes[k].i,nodes[k].j});
    reverse(matches.begin(),matches.end());
    vector<uint8_t> path;path.reserve(n+m);
    int i=0,j=0;
    for(auto [ni,nj]:matches){
        int da=ni-i-1,db=nj-j-1,common=min(da,db);
        if(i==0&&j==0){
            path.insert(path.end(),da-common,1);path.insert(path.end(),db-common,2);path.insert(path.end(),common,0);
        }else{
            path.insert(path.end(),common,0);path.insert(path.end(),da-common,1);path.insert(path.end(),db-common,2);
        }
        path.push_back(0);i=ni;j=nj;
    }
    int common=min(n-i,m-j);path.insert(path.end(),common,0);
    path.insert(path.end(),n-i-common,1);path.insert(path.end(),m-j-common,2);
    return merge_path(a,b,path);
}

Profile align_profiles(const Profile &a,const Profile &b) {
    int n=a.length(),m=b.length(),w=m+1;
    if(opt.sparseprofile||(size_t)n*m>25000000)return sparse_align_profiles(a,b);
    vector<float> score((size_t)(n+1)*w,0);
    vector<float> occa(n+1,0),occb(m+1,0);
    vector<float> boundarya(n+1,0),boundaryb(m+1,0);
    float wa=0,wb=0;
    for(int r=0;r<(int)a.ids.size();r++){
        wa+=seqweight[a.ids[r]];
        for(int i=0;i<n;i++)if(a.rows[r][i])occa[i+1]+=seqweight[a.ids[r]];
        for(int i=1;i<n;i++)if(a.rows[r][i-1]&&a.rows[r][i])boundarya[i]+=seqweight[a.ids[r]];
    }
    for(int r=0;r<(int)b.ids.size();r++){
        wb+=seqweight[b.ids[r]];
        for(int j=0;j<m;j++)if(b.rows[r][j])occb[j+1]+=seqweight[b.ids[r]];
        for(int j=1;j<m;j++)if(b.rows[r][j-1]&&b.rows[r][j])boundaryb[j]+=seqweight[b.ids[r]];
    }
    for(int ai=0;ai<(int)a.ids.size();ai++){
        int sa=a.ids[ai]; vector<int> amap(seqs[sa].seq.size()+1);
        for(int i=0;i<n;i++)if(a.rows[ai][i])amap[a.rows[ai][i]]=i+1;
        for(int bi=0;bi<(int)b.ids.size();bi++){
            int sb=b.ids[bi]; vector<int> bmap(seqs[sb].seq.size()+1);
            float weight=seqweight[sa]*seqweight[sb];
            for(int j=0;j<m;j++)if(b.rows[bi][j])bmap[b.rows[bi][j]]=j+1;
            const Sparse &p=posterior[sa*N+sb];
            for(int i=1;i<=p.n;i++){
                size_t base=(size_t)amap[i]*w;
                for(int z=p.off[i];z<p.off[i+1];z++)score[base+bmap[p.e[z].j]]+=weight*p.e[z].p;
            }
        }
    }
    if(opt.profilemix>0&&(a.ids.size()>1||b.ids.size()>1)){
        vector<array<float,21>> fa(n+1),fb(m+1),transformed(m+1);
        for(int r=0;r<(int)a.ids.size();r++)for(int i=0;i<n;i++)if(a.rows[r][i])
            fa[i+1][seqs[a.ids[r]].code[a.rows[r][i]-1]]+=seqweight[a.ids[r]]/occa[i+1];
        for(int r=0;r<(int)b.ids.size();r++)for(int j=0;j<m;j++)if(b.rows[r][j])
            fb[j+1][seqs[b.ids[r]].code[b.rows[r][j]-1]]+=seqweight[b.ids[r]]/occb[j+1];
        float odds[21][21];
        for(int x=0;x<21;x++)for(int y=0;y<21;y++)odds[x][y]=exp(subst[x][y]*0.34657359028f);
        for(int j=1;j<=m;j++)for(int x=0;x<21;x++)for(int y=0;y<21;y++)transformed[j][x]+=odds[x][y]*fb[j][y];
        for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){
            float product=0;for(int x=0;x<21;x++)product+=fa[i][x]*transformed[j][x];
            score[(size_t)i*w+j]+=opt.profilemix*occa[i]*occb[j]*(log(max(product,1e-10f))-opt.profileshift);
        }
    }
    vector<uint8_t> trace((size_t)(n+1)*w);
    vector<float> prev(w,0),curr(w,0);
    vector<float> gap(w,NEG);
    float opening=opt.profilegap*wa*wb;
    for(int j=1;j<=m;j++)trace[j]=2;
    for(int i=1;i<=n;i++){
        trace[(size_t)i*w]=1;curr[0]=0;
        float horizontal=NEG;
        for(int j=1;j<=m;j++){
            float best=prev[j-1]+score[(size_t)i*w+j]-opt.matchcut*occa[i]*occb[j];uint8_t op=0;
            float vcost=opt.gapstyle?opt.profilegap*occa[i]*boundaryb[j]:opening;
            float hcost=opt.gapstyle?opt.profilegap*occb[j]*boundarya[i]:opening;
            float vopen=prev[j]-(j==m?0:vcost),hopen=curr[j-1]-(i==n?0:hcost);
            float vextend=gap[j]-(j==m?0:opt.profileextend*occa[i]*wb);
            float hextend=horizontal-(i==n?0:opt.profileextend*occb[j]*wa);
            bool vx=vextend>=vopen,hy=hextend>=hopen;
            gap[j]=max(vextend,vopen);horizontal=max(hextend,hopen);
            if(gap[j]>best+1e-7f){best=gap[j];op=1;}
            if(horizontal>best+1e-7f){best=horizontal;op=2;}
            if(vx)op|=4;
            if(hy)op|=8;
            curr[j]=best;trace[(size_t)i*w+j]=op;
        }
        prev.swap(curr);
    }
    vector<uint8_t> path;int i=n,j=m,state=0;
    while(i||j){
        int t=trace[(size_t)i*w+j],op=state?state:(t&3);
        path.push_back(op);
        state=(op==1&&(t&4))?1:((op==2&&(t&8))?2:0);
        if(op!=2)--i;
        if(op!=1)--j;
    }
    reverse(path.begin(),path.end());
    return merge_path(a,b,path);
}

vector<vector<int>> tree_splits;
Profile progressive() {
    vector<Profile> cluster(N);vector<bool> live(N,true);
    vector<vector<float>> dist=similarity;
    for(int i=0;i<N;i++)cluster[i]=singleton(i);
    for(int step=1;step<N;step++){
        float best=-1;int a=-1,b=-1;
        for(int i=0;i<N;i++)if(live[i])for(int j=i+1;j<N;j++)if(live[j])
            if(dist[i][j]>best){best=dist[i][j];a=i;b=j;}
        float na=cluster[a].ids.size(),nb=cluster[b].ids.size();
        for(int k=0;k<N;k++)if(live[k]&&k!=a&&k!=b)
            dist[a][k]=dist[k][a]=(na*dist[a][k]+nb*dist[b][k])/(na+nb);
        if(cluster[a].ids.size()>1)tree_splits.push_back(cluster[a].ids);
        if(cluster[b].ids.size()>1)tree_splits.push_back(cluster[b].ids);
        cluster[a]=align_profiles(cluster[a],cluster[b]);live[b]=false;cluster[b]=Profile();
    }
    for(int i=0;i<N;i++)if(live[i])return move(cluster[i]);
    return {};
}

Profile subset(const Profile &p,const vector<bool> &select,bool val) {
    Profile out;
    for(int r=0;r<(int)p.ids.size();r++)if(select[p.ids[r]]==val){out.ids.push_back(p.ids[r]);out.rows.push_back(p.rows[r]);}
    int m=out.length(),target=0;
    for(int i=0;i<m;i++){
        bool occupied=false;for(auto &r:out.rows)if(r[i]){occupied=true;break;}
        if(occupied){for(auto &r:out.rows)r[target]=r[i];++target;}
    }
    for(auto &r:out.rows)r.resize(target);
    return out;
}

Profile refine(Profile p) {
    mt19937 rng(19680701);
    if(opt.refineorder)stable_sort(tree_splits.begin(),tree_splits.end(),[](const auto &a,const auto &b){return min(a.size(),N-a.size())>min(b.size(),N-b.size());});
    for(int step=0;step<opt.refinement;step++){
        if(elapsed_seconds()>runtime_budget)break;
        vector<bool> select(N,false);
        if(step<(int)tree_splits.size())for(int a:tree_splits[step])select[a]=true;
        else if(step< (int)tree_splits.size()+N) select[step-tree_splits.size()]=true;
        else for(int i=0;i<N;i++)select[i]=(rng()&1);
        int count=accumulate(select.begin(),select.end(),0);
        if(count==0||count==N)continue;
        Profile a=subset(p,select,true),b=subset(p,select,false);
        p=align_profiles(a,b);
    }
    return p;
}

void write_alignment(const Profile &p,const string &path) {
    auto parent=filesystem::path(path).parent_path();
    if(!parent.empty())filesystem::create_directories(parent);
    ofstream f(path);if(!f)throw runtime_error("cannot open output");
    for(int a=0;a<N;a++){
        auto it=find(p.ids.begin(),p.ids.end(),a);
        if(it==p.ids.end())throw runtime_error("internal error: missing row");
        int r=it-p.ids.begin(),pos=0;
        f<<'>'<<seqs[a].name<<'\n';
        for(int i=0;i<p.length();i++){
            int v=p.rows[r][i];
            if(v){if(v!=++pos)throw runtime_error("internal error: residue order");f<<seqs[a].seq[v-1];}
            else f<<'-';
            if((i+1)%80==0)f<<'\n';
        }
        if(p.length()%80)f<<'\n';
        if(pos!=(int)seqs[a].seq.size())throw runtime_error("internal error: sequence length");
    }
    f.flush();
    if(!f)throw runtime_error("output write failed");
}

void write_padded_fallback(const string &path){
    auto parent=filesystem::path(path).parent_path();
    if(!parent.empty())filesystem::create_directories(parent);
    ofstream f(path);if(!f)throw runtime_error("cannot open output");
    size_t width=0;for(const auto &s:seqs)width=max(width,s.seq.size());
    for(const auto &s:seqs){
        f<<'>'<<s.name<<'\n';
        for(size_t i=0;i<width;i++){
            f<<(i<s.seq.size()?s.seq[i]:'-');if((i+1)%80==0)f<<'\n';
        }
        if(width%80)f<<'\n';
    }
    f.flush();if(!f)throw runtime_error("output write failed");
}

int main(int argc,char **argv) {
    try{
        if(argc!=4)throw runtime_error("usage: aligner input output threads");
        int threads=max(1,atoi(argv[3]));omp_set_num_threads(threads);omp_set_dynamic(0);
        started=chrono::steady_clock::now();
        for(int i=0;i<LOG_TABLE_SIZE;i++)logtab[i]=log1pf(expf(-i/(float)LOG_RESOLUTION));
        prepare_models();
        seqs=read_fasta(argv[1]);N=seqs.size();
        runtime_budget=N<=34?480:3000;
        if(opt.canonical)stable_sort(seqs.begin(),seqs.end(),[](const Seq&a,const Seq&b){return a.seq<b.seq;});
        if(opt.structure>0)prepare_features();
        similarity.assign(N,vector<float>(N,0));posterior.resize(N*N);
        for(int a=0;a<N;a++){
            similarity[a][a]=1;
            for(int b=0;b<N;b++)if(a!=b)posterior[a*N+b]=Sparse(seqs[a].seq.size(),seqs[b].seq.size());
        }
        vector<pair<int,int>> jobs=choose_pair_jobs(threads);
        #pragma omp parallel for schedule(dynamic,1)
        for(int z=0;z<(int)jobs.size();z++){
            if(elapsed_seconds()>runtime_budget*.6)continue;
            try{
                auto [a,b]=jobs[z];Sparse p=pair_posterior(a,b);
                posterior[b*N+a]=p.transpose();posterior[a*N+b]=move(p);
            }catch(const bad_alloc&){}
        }
        omp_set_num_threads(threads);
        if(opt.verbose)cerr<<"pairs done at "<<elapsed_seconds()<<" s\n";
        compute_weights();
        if(opt.reprofile>0&&N>2&&elapsed_seconds()<runtime_budget*.5){
            make_residue_profiles();
            #pragma omp parallel for schedule(dynamic,1)
            for(int z=0;z<(int)jobs.size();z++){
                if(elapsed_seconds()>runtime_budget*.65)continue;
                try{
                    auto [a,b]=jobs[z];Sparse p=pair_posterior(a,b);
                    p=blend_sparse(posterior[a*N+b],p,opt.reprofile);
                    similarity[a][b]=similarity[b][a]=posterior_similarity(p);
                    posterior[b*N+a]=p.transpose();posterior[a*N+b]=move(p);
                }catch(const bad_alloc&){}
            }
            profiles_ready=false;
            for(auto &s:seqs)vector<array<float,21>>().swap(s.profile);
            compute_weights();
            if(opt.verbose)cerr<<"profile pass done at "<<elapsed_seconds()<<" s\n";
        }
        for(int it=0;it<opt.consistency&&elapsed_seconds()<runtime_budget*.8;it++)if(!relax_posteriors())break;
        if(reduced_pairs||opt.rebuildtree){
            #pragma omp parallel for schedule(dynamic,1)
            for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)similarity[a][b]=similarity[b][a]=posterior_similarity(posterior[a*N+b]);
        }
        if(opt.posteriorpower!=1)for(auto &p:posterior)for(auto &e:p.e)e.p=pow(e.p,opt.posteriorpower);
        if(opt.verbose)cerr<<"consistency done at "<<elapsed_seconds()<<" s\n";
        Profile result=progressive();
        if(N>2)result=refine(move(result));
        write_alignment(result,argv[2]);
        if(opt.verbose)cerr<<"aligned "<<N<<" sequences in "<<elapsed_seconds()<<" s\n";
    }catch(const bad_alloc&){
        vector<Sparse>().swap(posterior);
        if(N>0&&argc==4){
            try{write_padded_fallback(argv[2]);cerr<<"align: memory exhausted; emitted a residue-preserving padded alignment\n";return 0;}
            catch(const exception&){}
        }
        cerr<<"align: memory exhausted\n";return 1;
    }catch(const exception &e){cerr<<"align: "<<e.what()<<'\n';return 1;}
    return 0;
}
