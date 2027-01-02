// Reuse the production GRCh38 reader, allele indexing, AF ranks, masks and matching.
// Only sites shared by rank are eligible for comparisons between observed and unused bases.
#define ALLELE3_READER_ONLY
#include "rank_gradient.cpp"

namespace core {
struct Pair {
    long n=0,wins=0,ties=0;
    double x=0,y=0;
    void add(double observed,double control){
        if(!isfinite(observed)||!isfinite(control))return;
        n++; x+=observed; y+=control;
        if(abs(observed-control)<=1e-12)ties++;
        else if(observed<control)wins++;
    }
};
struct Effect {
    ofstream panel;
    explicit Effect(const string &dir):panel(dir+"/opportunity.tsv"){
        panel<<"chrom\tpos\tref\tALT1\tALT2\tother\tother_role\tPHRED1\tPHRED2\tother_PHRED\n"<<setprecision(12);
    }
    map<pair<string,string>,Pair> sums;
    void site(int p,Site&g,Site&a,Scores&s,const string&line){
        if(g.k!=a.k || g.k<2 || min(g.a[g.k-1].af,a.a[a.k-1].af)<.0001)return;
        for(int j=0;j<g.k;j++)if(g.a[j].b!=a.a[j].b)return;
        int anchor=g.a[0].b, later=g.a[1].b;
        int rival=g.k==2 ? 6-g.ref-anchor-later : g.a[2].b;
        string comparison=g.k==2?"ALT2_vs_unused":"ALT2_vs_ALT3";
        ++qc["H2_"+comparison];
        panel<<chr<<'\t'<<p<<'\t'<<DNA[g.ref]<<'\t'<<DNA[anchor]<<'\t'<<DNA[later]<<'\t'<<DNA[rival]<<'\t'
             <<(g.k==2?"unused":"ALT3")<<'\t'<<s.ph[anchor]<<'\t'<<s.ph[later]<<'\t'<<s.ph[rival]<<'\n';
        auto calc=[&](const double *v,string name){
            sums[{comparison,name}].add(abs(v[anchor]-v[later]),abs(v[anchor]-v[rival]));
        };
        calc(s.ph,"PHRED");calc(s.raw,"AVI_RAW");calc(s.sp,"SPLICE_abs");
        // AVI feature contributions, never interpreted as expression change or tissue direction.
        auto cols=split(line,'\t'),alts=split(cols[4],',');
        vector<array<double,4>> feature;
        for(auto key:{"MAX_ABS_ATAC","MAX_ABS_DNASE","MAX_ABS_CHIP_TF","MAX_ABS_CHIP_HISTONE",
                      "MAX_ABS_CAGE","MAX_ABS_RNA_SEQ","MAX_ABS_PROCAP","MAX_ABS_POLYADENYLATION"}){
            auto v=scores(tag(cols[7],string("AG_SHAP_")+key),3);
            for(double t:v)if(!isfinite(t))return;
            array<double,4> x={};
            for(int j=0;j<3;j++)x[id(alts[j][0])]=v[j];
            feature.push_back(x);
        }
        auto dist=[&](int i){
            double aa=0,bb=0,ab=0;
            for(auto&v:feature){aa+=v[anchor]*v[anchor];bb+=v[i]*v[i];ab+=v[i]*v[anchor];}
            return aa>0&&bb>0 ? 1.-clamp(ab/sqrt(aa*bb),-1.,1.) : double(NAN);
        };
        sums[{comparison,"AVI_SHAP_cosine_distance"}].add(dist(later),dist(rival));
    }
    void save(const string &dir){
        panel.close();check(bool(panel),"Invalid opportunity export");
        ofstream f(dir+"/effect.tsv");
        f<<"chrom\tcontrast\tmeasure\tn\tsum_ALT2_distance\tsum_other_distance\twins\tties\n"<<setprecision(16);
        for(auto&entry:sums){
            auto&v=entry.second;
            f<<chr<<'\t'<<entry.first.first<<'\t'<<entry.first.second<<'\t'<<v.n<<'\t'<<v.x<<'\t'<<v.y<<'\t'<<v.wins<<'\t'<<v.ties<<'\n';
        }
        f.close();check(bool(f),"Effect output incomplete");
    }
};
}
int main(int argc,char**argv)try{
    if(argc==5&&string(argv[1])=="--index")return ctx::build_index(argv[2],argv[3],argv[4]);
    check(argc==8,"Expected chrom, gnomAD, All of Us, atlas, BED, output, index");
    chr=argv[1];string dir=argv[6],inputs=argv[7];
    Track g(argv[2],0,inputs,dir),a(argv[3],1,inputs,dir);
    Atlas atlas(argv[4]);Mask mask(argv[5]);ctx::Context context(dir,inputs);
    core::Effect effects(dir);
    while(min(g.pos,a.pos)<END){
        long p=min(g.pos,a.pos);
        Site x[2];int j=0;
        for(auto t:{&g,&a}){
            if(t->pos==p){
                if(t->get("alts").find(',')!=string::npos || (g.pos==p&&a.pos==p) || x[0].k)
                    x[j]=t->decode();
                t->next();
            }
            j++;
        }
        // Track::next can advance the first stream, so decode the peer whenever the first was present.
        for(int i=0;i<2;i++)if(x[i].clean&&!x[i].tie&&x[i].k>=2){
            ++qc[cohorts[i]+"_ALT2"];
            if(x[i].k==3)++qc[cohorts[i]+"_ALT3"];
        }
        if(mask.hit(p)){++qc["masked"];continue;}
        bool joint=x[0].k&&x[1].k&&x[0].a[0].b==x[1].a[0].b&&min(x[0].a[0].af,x[1].a[0].af)>=.0001;
        if(!joint&&x[0].k<2)continue;
        string bg;auto line=atlas.locate(p,bg);Scores scores;
        if(!line||code(bg,1)<0){++qc["no_context"];continue;}
        bool complete=scores.parse(*line);
        if(!complete){++qc["no_AVI_triad"];scores=Scores();}
        else ++qc["complete_AVI_triad"];
        for(int i=0;i<2;i++)if(x[i].k&&x[i].ref!=id(bg[3]))++qc[cohorts[i]+"_REF_conflict"];
        if(x[0].clean&&x[1].clean&&!x[0].tie&&!x[1].tie&&x[0].ref==id(bg[3])&&x[1].ref==x[0].ref
           &&x[0].k==2&&x[1].k==2&&min(x[0].a[1].af,x[1].a[1].af)>=.0001){
            const bool same=x[0].a[0].b==x[1].a[0].b&&x[0].a[1].b==x[1].a[1].b;
            const bool flipped=x[0].a[0].b==x[1].a[1].b&&x[0].a[1].b==x[1].a[0].b;
            if(same||flipped)++qc["shared_two_ALT_set"];
            if(flipped)++qc["same_set_changed_order"];
        }
        context.visit(int(p),x,scores,bg,code(bg,1));
        if(complete&&joint&&x[0].clean&&x[1].clean&&!x[0].tie&&!x[1].tie&&x[0].ref==id(bg[3])&&x[1].ref==x[0].ref)
            effects.site(int(p),x[0],x[1],scores,*line);
    }
    check(qc["gnomad_ALL"]>0&&qc["allofus_ALL"]>0&&qc["joint_anchors"]>0,"No joint GRCh38 anchors");
    check(qc["complete_AVI_triad"]>0,"Missing all three-ALT PHRED scores for this chromosome");
    context.finish();effects.save(dir);
    g.subset.close();a.subset.close();check(bool(g.subset)&&bool(a.subset),"Regional output incomplete");
    ofstream q(dir+"/qc.tsv");q<<"chrom\tmetric\tvalue\n";
    for(auto&x:qc)q<<chr<<'\t'<<x.first<<'\t'<<x.second<<'\n';
    q.close();check(bool(q),"QC output incomplete");
    return 0;
}catch(exception&e){cerr<<chr<<": "<<e.what()<<'\n';return 2;}
