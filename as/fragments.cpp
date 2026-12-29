#include <htslib/sam.h>
#include <bits/stdc++.h>
using namespace std;
struct Site{char a,b; int x,y,r=0,t=0; vector<string> genes;};
struct Gene{long n=0,m=0,q=0,a=0,b=0,e=0;};
map<string,map<int,Site>> db;
map<string,Gene> gene;
unordered_map<string,vector<pair<Site*,char>>> seen;
long nf=0,nm=0,nc=0;
void flush(){
 for(auto &f:seen){
  auto &v=f.second; sort(v.begin(),v.end());
  map<string,pair<int,int>> counts;
  for(size_t i=0,j;i<v.size();i=j){
   j=i+1;while(j<v.size()&&v[j].first==v[i].first)j++;
   if(v[i].second!=v[j-1].second)continue;
   Site &s=*v[i].first; char c=v[i].second;
   if(c==s.a)s.r++;else if(c==s.b)s.t++;else continue;
   for(auto &g:s.genes){auto &k=counts[g];if(c==s.a)k.first++;else k.second++;}
  }
  bool multi=false,conf=false;
  for(auto &p:counts){auto &g=gene[p.first];int a=p.second.first,b=p.second.second;
   g.n++;if(a+b>1){g.m++;multi=true;g.e+=a+b-1;}
   if(a&&b){g.q++;conf=true;}else if(a)g.a++;else g.b++;
  }
  nf+=!counts.empty();nm+=multi;nc+=conf;
 }
 seen.clear();
}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 for(auto suffix:{".genes",".diff",".qc"})if(ifstream(string(argv[1])+suffix))return 3;
 string sm=argv[1],chr,g;int pos,x,y;char a,b;
 ifstream in(sm+".sites");while(in>>chr>>pos>>a>>b>>x>>y>>g){
 auto &s=db[chr][pos];s.a=a;s.b=b;s.x=x;s.y=y;s.genes.push_back(g);gene[g];}
 assert(in.eof()&&!gene.empty());
 samFile *fp=sam_open(argv[2],"r");assert(fp); hts_set_threads(fp,2);
 auto h=sam_hdr_read(fp);auto r=bam_init1();int prev=-1,rc;
 map<int,Site>*sites=nullptr; map<int,Site>::iterator it;
 while((rc=sam_read1(fp,h,r))>=0){
 auto &z=r->core;int fl=z.flag;if((fl&0x504)||((fl&1)&&(!(fl&2)||(fl&8))))continue;
 if(z.tid!=prev){flush();prev=z.tid;sites=&db[h->target_name[z.tid]];it=sites->begin();}
 int p=z.pos+1,q=0;while(it!=sites->end()&&it->first<p)++it;
 if(it==sites->end()||it->first>bam_endpos(r))continue;
 auto w=it;
 for(unsigned i=0;i<z.n_cigar&&w!=sites->end();i++){
 auto op=bam_get_cigar(r)[i];int len=bam_cigar_oplen(op),t=bam_cigar_type(bam_cigar_op(op));
 if(t&2){while(w!=sites->end()&&w->first<p+len){
 if(t==3||bam_cigar_op(op)==BAM_CDEL){
 char c=t==3?seq_nt16_str[bam_seqi(bam_get_seq(r),q+w->first-p)]:'-';
 seen[bam_get_qname(r)].emplace_back(&w->second,c);}
 ++w;} p+=len;}if(t&1)q+=len;
 }}
 assert(rc==-1);flush();
 ofstream err(sm+".diff"); long n=0,nd=0,delta=0;
 for(auto &ch:db)for(auto &k:ch.second){auto&s=k.second;n++;
 if(s.r!=s.x||s.t!=s.y){nd++;delta+=abs(s.x-s.r)+abs(s.y-s.t);err<<ch.first<<" "<<k.first<<" "<<s.x<<" "<<s.y<<" "<<s.r<<" "<<s.t<<" "<<s.genes[0]<<"\n";}}
 ofstream out(sm+".genes");for(auto &k:gene){auto&d=k.second;out<<sm<<"\t"<<k.first<<"\t"<<d.n<<"\t"<<d.m<<"\t"<<d.q<<"\t"<<d.a<<"\t"<<d.b<<"\t"<<d.e<<"\n";}
 ofstream stat(sm+".qc");stat<<sm<<" "<<n<<" "<<nd<<" "<<delta<<" "<<nf<<" "<<nm<<" "<<nc<<"\n";
}
