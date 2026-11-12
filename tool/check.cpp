// Development-only mathematical checks for the two dynamic programs.
#define main alignment_program_main
#include "align.cpp"
#undef main
#include <functional>

Seq make_sequence(string name,string text){
    Seq s;s.name=name;s.seq=text;
    for(char c:text)s.code.push_back(alphabet.find(c));
    return s;
}

void check_partition(const string &x,const string &y,bool use_long){
    seqs={make_sequence("x",x),make_sequence("y",y)};N=2;
    Model model=models.front();
    model.go=3.2;model.ge=1.1;model.to=.7;model.te=.1;
    model.lgo=4.9;model.lge=.15;
    int n=x.size(),m=y.size();
    vector<double> joint((n+1)*(m+1),0);double total=0;
    vector<pair<int,int>> matches;
    double scale=.34657359028/model.temp;
    function<void(int,int,int,double)> visit=[&](int i,int j,int state,double weight){
        if(i==n&&j==m){
            if(state>2)return;
            total+=weight;for(auto [a,b]:matches)joint[a*(m+1)+b]+=weight;return;
        }
        if(i<n&&j<m){
            matches.push_back({i+1,j+1});
            double score=model.scores[seqs[0].code[i]][seqs[1].code[j]]-model.shift;
            visit(i+1,j+1,0,weight*exp(score*scale));matches.pop_back();
        }
        if(i<n&&(state==0||state==1)){
            bool terminal=j==0||j==m;
            double penalty=state==0?(terminal?model.to:model.go):(terminal?model.te:model.ge);
            visit(i+1,j,1,weight*exp(-penalty*scale));
        }
        if(j<m&&(state==0||state==2)){
            bool terminal=i==0||i==n;
            double penalty=state==0?(terminal?model.to:model.go):(terminal?model.te:model.ge);
            visit(i,j+1,2,weight*exp(-penalty*scale));
        }
        if(use_long&&i<n&&j>0&&j<m&&(state==0||state==3))
            visit(i+1,j,3,weight*exp(-(state==0?model.lgo:model.lge)*scale));
        if(use_long&&j<m&&i>0&&i<n&&(state==0||state==4))
            visit(i,j+1,4,weight*exp(-(state==0?model.lgo:model.lge)*scale));
    };
    visit(0,0,0,1);
    Sparse p=use_long?pair_posterior_model<true>(0,1,model):pair_posterior_model<false>(0,1,model);
    vector<double> actual(joint.size());
    for(int i=1;i<=n;i++)for(int z=p.off[i];z<p.off[i+1];z++)actual[i*(m+1)+p.e[z].j]=p.e[z].p;
    for(size_t k=0;k<joint.size();k++)if(abs(actual[k]-joint[k]/total)>2e-5)
        throw runtime_error("forward/backward disagrees with path enumeration");
}

float profile_objective(const Profile &p,const Sparse &support){
    float score=0;int i=0,j=0,state=0;
    for(int c=0;c<p.length();c++){
        bool a=p.rows[0][c],b=p.rows[1][c];
        if(a&&b){
            ++i;++j;state=0;
            for(int z=support.off[i];z<support.off[i+1];z++)if(support.e[z].j==j)score+=support.e[z].p;
        }else if(a){if(state!=1&&j>0&&j<support.m)score-=opt.profilegap;++i;state=1;}
        else if(b){if(state!=2&&i>0&&i<support.n)score-=opt.profilegap;++j;state=2;}
    }
    return score;
}

int main(){
    started=chrono::steady_clock::now();
    for(int i=0;i<LOG_TABLE_SIZE;i++)logtab[i]=log1pf(expf(-i/(float)LOG_RESOLUTION));
    prepare_models();opt.cutoff=1e-10;rowlimit=1000;
    for(auto pair:vector<pair<string,string>>{{"",""},{"A",""},{"","AG"},{"A","W"},{"ACD","AED"},{"ACGD","AGLD"}})
        for(bool use_long:{false,true})check_partition(pair.first,pair.second,use_long);
    opt.profilemix=0;opt.matchcut=0;opt.profileextend=0;opt.gapstyle=0;
    mt19937 random(5488);
    for(int test=0;test<300;test++){
        int n=1+random()%15,m=1+random()%15;
        seqs={make_sequence("x",string(n,'A')),make_sequence("y",string(m,'A'))};N=2;seqweight={1,1};
        Sparse support(n,m);
        for(int i=1;i<=n;i++){
            support.off[i]=support.e.size();
            for(int j=1;j<=m;j++)if(random()%4==0)support.e.push_back({j,(1+random()%100)/100.0f});
        }
        support.off[n+1]=support.e.size();posterior=vector<Sparse>(4);posterior[1]=support;posterior[2]=support.transpose();
        opt.profilegap=(random()%100)/100.0f;
        opt.sparseprofile=0;Profile dense=align_profiles(singleton(0),singleton(1));
        opt.sparseprofile=1;Profile sparse=align_profiles(singleton(0),singleton(1));
        if(abs(profile_objective(dense,support)-profile_objective(sparse,support))>1e-4)
            throw runtime_error("sparse and rectangular profile scores disagree");
    }
    cout<<"Exhaustive partition checks and 300 sparse/dense profile checks passed.\n";
}
