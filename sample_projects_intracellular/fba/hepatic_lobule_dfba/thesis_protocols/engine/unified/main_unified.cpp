#define main archived_types_entry_not_called
#include "src/zonation_2d_native_groups/native.cpp"
#undef main
#include "custom_modules/custom.h"
#include <array>
#include <chrono>
#include <cstdlib>
#include <sys/resource.h>
struct ResourceField {Field f;int density;bool uptake;};
#include "joint_nr.h"
#include "src/lobule_native_perfusion/perfusion.h"
#include "vascular_aq.h"
#include "tumor_lp.h"
using Matrix=std::vector<std::vector<double>>;
#include "cache_kt.h"
#include "src/cadence/sink.h"
struct PhaseClock {
    using Clock=std::chrono::steady_clock;
    Clock::time_point start=Clock::now(),last=start;
    std::string phase="config";
    std::map<std::string,double> seconds;
    void mark(const std::string& next){auto now=Clock::now();seconds[phase]+=std::chrono::duration<double>(now-last).count();last=now;phase=next;}
    void finish(const std::string& path){mark("unmeasured_profile_write");std::ofstream f(path);f<<std::setprecision(17)<<"{\"profiled_wall_s\":"<<std::chrono::duration<double>(last-start).count()<<",\"phases\":{";bool first=true;for(auto p:seconds){if(!first)f<<',';first=false;f<<'"'<<p.first<<"\":"<<p.second;}f<<"}}\n";}
};
std::string output;
long long passive_checks=0,unexpected_updates=0,writers=0,phenotypes=0,mechanics=0;
double writer_drift=0;
double diff(const std::vector<double>& a,const std::vector<double>& b){need(a.size()==b.size(),"Shape");double d=0;for(size_t i=0;i<a.size();++i)d=std::max(d,std::abs(a[i]-b[i]));return d;}
void raw(std::ostream& s,const std::vector<double>& a){s.write(reinterpret_cast<const char*>(a.data()),a.size()*sizeof(double));need(bool(s),"Evidence_write");}
void raw(std::ostream& s,const Matrix& a){for(auto& row:a)raw(s,row);}
std::vector<double> values(const char* text,int n){std::istringstream s(text);std::vector<double>a(n);for(double& x:a)need(bool(s>>x)&&std::isfinite(x),"Input");double tail;need(!(s>>tail),"Extra_input");return a;}
void forbidden(const char* reason){std::ofstream f(output+"/unexpected.json");f<<"{\"reason\":\""<<reason<<"\"}\n";f.close();std::cerr<<"UNEXPECTED "<<reason<<std::endl;std::exit(43);}

struct CoordinatedHost:dFBAIntracellular {
    bool need_update() override {++passive_checks;return false;}
    void update(Cell*,Phenotype&,double) override {++unexpected_updates;forbidden("individual_update");}
    void update() override {++unexpected_updates;forbidden("individual_optimize");}
};
extern "C" void __real__ZN6BioFVM11Basic_Agent29simulate_secretion_and_uptakeEPNS_16MicroenvironmentEd(Basic_Agent*,Microenvironment*,double);
static double VAQ=.008;
extern "C" void __wrap__ZN6BioFVM11Basic_Agent29simulate_secretion_and_uptakeEPNS_16MicroenvironmentEd(Basic_Agent* a,Microenvironment* m,double dt){
    ++writers;for(auto p:{a->secretion_rates,a->uptake_rates,a->net_export_rates})for(double x:*p)if(x!=0)forbidden("second_native_debit");
    int voxel=static_cast<Cell*>(a)->get_current_voxel_index();auto before=(*m)(voxel);
    __real__ZN6BioFVM11Basic_Agent29simulate_secretion_and_uptakeEPNS_16MicroenvironmentEd(a,m,dt);
    writer_drift=std::max(writer_drift,diff(before,(*m)(voxel))*VAQ);if(writer_drift>1e-12)forbidden("native_writer_drift");
}
extern "C" void __wrap__ZN6BioFVM16Microenvironment24simulate_diffusion_decayEd(Microenvironment*,double){forbidden("duplicate_diffusion");}
extern "C" void __wrap__Z32custom_microenvironment_functiond(double){forbidden("legacy_source");}
std::vector<int> pc(3000,0),mc(3000,0);
void phenotype_marker(Cell* c,Phenotype&,double){++phenotypes;++pc.at(c->ID);}
void mechanics_marker(Cell* c,Phenotype&,double){++mechanics;++mc.at(c->ID);}
void zero(std::vector<double>& v){std::fill(v.begin(),v.end(),0.);}

int main(int argc,char** argv){try{
    if(argc==4&&std::string(argv[1])=="sink_fault")return sink_fault_test(argv[2],argv[3]);
    PhaseClock timing;
    std::vector<std::string> default_args;std::vector<char*> default_argv;bool default_mode=false;std::string default_config;
    if(argc==1||argc==2){
        default_mode=true;default_config=argc==2?argv[1]:"config/PhysiCell_settings.xml";
        pugi::xml_document probe;need(probe.load_file(default_config.c_str()),"Default_config_readable");
        std::string first=probe.child("PhysiCell_settings").child("finite_resource_control").child("case").attribute("label").value();need(!first.empty(),"Default_config_has_case");
        int rc_mkdir=std::system("mkdir -p output/raw");(void)rc_mkdir;
        default_args={argv[0],default_config,first,"output/raw","replay","warm","gzip"};for(auto& s:default_args)default_argv.push_back(&s[0]);argv=default_argv.data();argc=(int)default_argv.size();
    }
    need(argc==7&&load_PhysiCell_config_file(argv[1]),"Isolated_XML");omp_set_num_threads(1);
    std::string format=argv[6];need(format=="raw"||format=="gzip","Output_format");bool zip=format=="gzip";std::string suffix=zip?".gz":"";
    std::string label=argv[2];output=argv[3];bool reject=std::string(argv[4])=="reject_after_one";
    std::string cache_mode=argv[5];need(cache_mode=="cold"||cache_mode=="warm","Cache_mode");bool use_cache=cache_mode=="warm";
    bool use_tumor_cache=use_cache;if(const char* tc_env=std::getenv("TUMOR_CACHE"))use_tumor_cache=(std::string(tc_env)!="0");
    auto cfg=physicell_config_root.child("finite_resource_control");need(cfg.attribute("metabolic_scheduler_control").as_bool(),"Not_root_dropin");const double PHI=cfg.attribute("aqueous_fraction").as_double(1.0);need(PHI>0.&&PHI<=1.,"Aqueous_fraction_range");VAQ=.008*PHI;const bool O2_MONO=cfg.attribute("o2_monolithic").as_bool(false);std::cout<<"aqueous_fraction="<<std::setprecision(17)<<PHI<<" voxel_aqueous_nL="<<VAQ<<" o2_monolithic="<<O2_MONO<<"\n";
    auto item=cfg.find_child_by_attribute("case","label",label.c_str());need(item,"Case");
    double dt=item.attribute("dt").as_double(),F=item.attribute("F").as_double();int steps=item.attribute("steps").as_int();
    need(dt>0&&dt<=1&&steps>=1&&steps<=2000,"Bounded_cases");double DTP=item.attribute("dt_phenotype").as_double(2.),DTM=item.attribute("dt_mechanics").as_double(.1);const int RP=std::lround(DTP/dt),RM=std::lround(DTM/dt);need(RP>=1&&RM>=1&&std::abs(RP*dt-DTP)<1e-9&&std::abs(RM*dt-DTM)<1e-9,"Cadence_integers");
    timing.mark("model_template");std::string model=cfg.attribute("model").value();LP lp(model);long long setup_initial_solve_calls=1;GLUCOSE_REWARD=item.attribute("glucose_reward").as_double(0);if(GLUCOSE_REWARD!=0)GLUCOSE_COL=lp.model.getReactionIndex("R_EX_HC00040_s");
    timing.mark("cell_setup");setup_microenvironment();auto container=create_cell_container_for_microenvironment(microenvironment,30.);create_cell_types();load_cells_from_pugixml();
    const int NHOST=(int)all_cells->size();need(NHOST==item.attribute("hosts").as_int(NHOST)&&NHOST>0&&NHOST<=NHOST&&microenvironment.number_of_voxels()==2500,"Population_mesh");
    PhysiCell_settings.rules_enabled=false;PhysiCell_settings.disable_automated_spring_adhesions=true;default_microenvironment_options.calculate_gradients=false;
    std::vector<ResourceField> fields;
    for(auto node:cfg.children("field")){ResourceField f;f.f.name=node.attribute("name").value();f.f.rid="R_"+std::string(node.attribute("reaction").value());f.f.column=lp.model.getReactionIndex(f.f.rid);f.density=microenvironment.find_density_index(f.f.name);f.uptake=node.attribute("uptake").as_bool();f.f.carbon=node.attribute("C").as_double();f.f.nitrogen=node.attribute("N").as_double();need(f.f.column>=0&&f.density>=0,"Mapping");fields.push_back(f);}
    need(fields.size()==NF&&fields[0].f.column==lp.oi,"Fields");
    std::vector<int> vox(NHOST);std::vector<std::vector<int>> members(2500);std::vector<std::array<double,4>> identity;
    std::set<const void*> models,reactions,metabolites;
    Matrix lower(NHOST,lp.lower),upper(NHOST,lp.upper);
    std::ofstream hosts(output+"/hosts.csv");hosts<<"cell_id,voxel,x,y,z\n"<<std::setprecision(17);
    timing.mark("host_installation_and_checks");
    for(int c=0;c<NHOST;++c){auto cell=(*all_cells)[c];auto& p=cell->phenotype;need(cell->ID==c&&p.intracellular==nullptr&&!p.death.dead&&!cell->is_out_of_domain,"Host_identity");
        vox[c]=cell->get_current_voxel_index();members[vox[c]].push_back(c);identity.push_back({cell->position[0],cell->position[1],cell->position[2],p.volume.total});
        hosts<<c<<','<<vox[c]<<','<<cell->position[0]<<','<<cell->position[1]<<','<<cell->position[2]<<'\n';
        cell->is_movable=false;cell->functions.update_phenotype=phenotype_marker;cell->functions.custom_cell_rule=mechanics_marker;cell->functions.volume_update_function=nullptr;cell->functions.contact_function=nullptr;cell->functions.update_velocity=nullptr;cell->functions.update_migration_bias=nullptr;
        zero(p.secretion.secretion_rates);zero(p.secretion.uptake_rates);zero(p.secretion.net_export_rates);zero(p.death.rates);for(auto& row:p.cycle.data.transition_rates)zero(row);
        zero(p.cell_transformations.transformation_rates);zero(p.cell_interactions.live_phagocytosis_rates);zero(p.cell_interactions.attack_rates);zero(p.cell_interactions.fusion_rates);p.cell_interactions.apoptotic_phagocytosis_rate=0;p.cell_interactions.necrotic_phagocytosis_rate=0;p.cell_interactions.other_dead_phagocytosis_rate=0;
        auto m=new CoordinatedHost();m->experimental_culture=true;m->use_metabolic_death=false;m->sbml_filename=model;
        m->sbml_model=lp.model;++setup_initial_solve_calls;
        need(m->sbml_model.isInitialized()&&m->sbml_model.reactions.size()==NR&&m->sbml_model.metabolites.size()==NM,"Individual_model_shape");
        for(int j=0;j<NR;++j){auto a=m->sbml_model.reactions[j],b=lp.model.reactions[j];need(a!=b&&a->getId()==b->getId()&&a->getMetabolites()==b->getMetabolites()&&a->getLowerBound()==b->getLowerBound()&&a->getUpperBound()==b->getUpperBound(),"Deep_model_identity");reactions.insert(a);}
        for(auto a:m->sbml_model.metabolites)metabolites.insert(a);models.insert(m);p.intracellular=m;
        if(c%500==499)std::cout<<"initialized "<<c+1<<" individual hosts"<<std::endl;
    }hosts.close();need(models.size()==NHOST&&reactions.size()==NHOST*(size_t)NR&&metabolites.size()==NHOST*(size_t)NM,"No_shared_model_objects");
    timing.mark("case_setup");{auto bsn=cfg.child("bound_sets");for(auto bs:bsn.children("set")){int j=lp.model.getReactionIndex("R_"+std::string(bs.attribute("reaction").value()));need(j>=0,"Set_column");double lo=bs.attribute("lower").as_double(),hi=bs.attribute("upper").as_double();need(std::isfinite(lo)&&std::isfinite(hi)&&lo<=hi,"Set_bounds");for(int c=0;c<NHOST;++c){lower[c][j]=lo;upper[c][j]=hi;}}}int count=0;for(auto row:cfg.child("capacity_maps").children("profile")){int c=row.attribute("cell_id").as_int();need(c==count++,"Profile_order");for(std::string rid:{"r0054","r0353","r0396","r0123","r0487"}){int j=lp.model.getReactionIndex("R_"+rid);double factor=row.attribute(rid.c_str()).as_double();need(factor>0,"Factor");if(rid=="r0054")lower[c][j]*=factor;else upper[c][j]*=factor;}double gub=row.attribute("glucose_ub").as_double(-1),gcap=row.attribute("glycogen_cap").as_double(1.0);if(gub>=0){int jg2=lp.model.getReactionIndex("R_EX_HC00040_s");lower[c][jg2]=0;upper[c][jg2]=gub;}if(gcap!=1.0){upper[c][lp.model.getReactionIndex("R_GLYCOGEN_SUPPLY")]*=gcap;}double st=row.attribute("serine_task").as_double(-1),ut=row.attribute("urea_task").as_double(-1);if(st>=0){int js=lp.model.getReactionIndex("R_EX_HC00068_s");need(js>=0,"Serine_column");lower[c][js]=st;upper[c][js]=st;}if(ut>=0){int ju=lp.model.getReactionIndex("R_EX_HC00089_s");need(ju>=0,"Urea_column");lower[c][ju]=ut;upper[c][ju]=ut;}double tg=row.attribute("task_glucose").as_double(1.0);need(tg>0,"Task_factor");if(tg!=1.0){int jg=lp.model.getReactionIndex("R_EX_HC00040_s"),jh=lp.model.getReactionIndex("R_GLYCOGEN_SUPPLY");lower[c][jg]*=tg;upper[c][jg]*=tg;upper[c][jh]*=tg;}}
    {auto bsn=cfg.child("bound_scales");for(auto bs:bsn.children("scale")){int j=lp.model.getReactionIndex("R_"+std::string(bs.attribute("reaction").value()));need(j>=0,"Scale_column");double fl=bs.attribute("lower").as_double(1.0),fu=bs.attribute("upper").as_double(1.0);need(fl>0&&fu>0,"Scale_factor");for(int c=0;c<NHOST;++c){lower[c][j]*=fl;upper[c][j]*=fu;}}}
    need(count==NHOST,"Profiles");
    int KF=-1,KJ=-1;bool KSAT=false;std::vector<double> KE(NHOST,0.),KP(NHOST,0.);std::ofstream klog,sreal_log;
    {auto kn=cfg.child("kinetic_exchange");if(kn){
        std::string fn=kn.attribute("field").value();for(int f=0;f<NF;++f)if(fields[f].f.name==fn)KF=f;need(KF>=0,"Kinetic_field");need(fields[KF].uptake,"Kinetic_field_must_allow_uptake");KJ=fields[KF].f.column;
        std::string kmode=kn.attribute("mode").as_string("fixed");need(kmode=="fixed"||kmode=="saturable","Kinetic_mode");KSAT=(kmode=="saturable");
        double srew=kn.attribute("serine_reward").as_double(0.0);need(std::isfinite(srew)&&srew>=0.0,"Serine_reward_nonneg");
        if(srew>0.0){SERINE_REWARD=srew;SERINE_COL=KJ;}
        double e0=kn.attribute("E_default").as_double(NAN),p0=kn.attribute("P_default").as_double(NAN);need(std::isfinite(e0)&&std::isfinite(p0)&&p0>=0,"Kinetic_defaults");
        for(int c=0;c<NHOST;++c){KE[c]=e0;KP[c]=p0;}
        int nh=0;for(auto h:kn.children("host")){int c=h.attribute("id").as_int(-1);need(c>=0&&c<NHOST,"Kinetic_host");KE[c]=h.attribute("E").as_double(NAN);KP[c]=h.attribute("P").as_double(NAN);need(std::isfinite(KE[c])&&std::isfinite(KP[c])&&KP[c]>=0,"Kinetic_host_values");++nh;}
        kinetic_columns.insert(KJ);
        std::cout<<"kinetic_exchange field="<<fn<<" column="<<KJ<<" mode="<<kmode<<" serine_reward="<<SERINE_REWARD<<" host_overrides="<<nh<<std::endl;
    }}
    for(int c=0;c<NHOST;++c)for(auto f:fields)if(!f.uptake)lower[c][f.f.column]=std::max(lower[c][f.f.column],0.);
    std::ofstream bounds(output+"/bounds.f64",std::ios::binary);for(int c=0;c<NHOST;++c)for(int j=0;j<NR;++j)raw(bounds,std::vector<double>{lower[c][j],upper[c][j]});bounds.close();
    Matrix initial(2500),initialflux(NHOST);count=0;for(auto row:cfg.child("initial_stocks").children("voxel")){need(row.attribute("id").as_int()==count,"Stock_order");initial[count++]=values(row.child_value(),NF);}need(count==2500,"Stocks");
    count=0;for(auto row:cfg.child("frozen_inputs").children("cell")){need(row.attribute("id").as_int()==count,"Flux_order");initialflux[count++]=values(row.child_value(),NR);}need(count==NHOST,"Fluxes");
auto q=initial;auto vc=cfg.child("vascular");need(vc,"Vascular_config");const double ge=vc.attribute("ge").as_double(),gw=item.attribute("gw").as_double(vc.attribute("gw").as_double()),plasma=item.attribute("plasma_flow_nL_min").as_double(vc.attribute("plasma_flow_nL_min").as_double()),Vb=item.attribute("blood_volume_nL").as_double(vc.attribute("blood_volume_nL").as_double());auto nm_d=values(vc.child("node_map").child_value(),2500);std::vector<int> node_map(nm_d.begin(),nm_d.end());std::vector<double> Cin(NF,0.);for(auto in:vc.children("inlet")){bool found=false;for(int f=0;f<NF;++f)if(fields[f].f.name==in.attribute("field").value()){Cin[f]=in.attribute("mM").as_double();found=true;}need(found,"Inlet_field");}std::vector<std::vector<double>> vessel(NF,std::vector<double>(SerialTransport::K,0.)),vessel_prop;for(int f=0;f<NF;++f)vessel[f].assign(SerialTransport::K,Cin[f]);const double Vnode=Vb/SerialTransport::K;
    auto actual_fields=[&](){Matrix a(2500,std::vector<double>(NF));for(int v=0;v<2500;++v)for(int f=0;f<NF;++f)a[v][f]=microenvironment(v)[fields[f].density]*VAQ;return a;};
    auto actual_flux=[&](){Matrix a(NHOST,std::vector<double>(NR));for(int c=0;c<NHOST;++c){auto m=static_cast<CoordinatedHost*>((*all_cells)[c]->phenotype.intracellular);for(int j=0;j<NR;++j)a[c][j]=m->sbml_model.reactions[j]->getFluxValue();}return a;};
    for(int c=0;c<NHOST;++c){auto m=static_cast<CoordinatedHost*>((*all_cells)[c]->phenotype.intracellular);for(int j=0;j<NR;++j){m->sbml_model.reactions[j]->setLowerBound(lower[c][j]);m->sbml_model.reactions[j]->setUpperBound(upper[c][j]);m->sbml_model.reactions[j]->setFluxValue(initialflux[c][j]);}}
    for(int v=0;v<2500;++v)for(int f=0;f<NF;++f)microenvironment(v)[fields[f].density]=q[v][f]/VAQ;
    CacheMap templates;int occupied=0;for(auto& group:members)if(!group.empty()){++occupied;if(!templates.count(group.size()))templates.emplace(group.size(),std::unique_ptr<MeasuredJoint>(new MeasuredJoint(lp,fields,group.size(),dt)));}
    const int OCC=item.attribute("occupied").as_int(1884);need(occupied==OCC,"Occupied_voxels");std::vector<double> wallw(2500,1.0);{auto tn=cfg.child("tumor_network");if(tn)for(auto wv:tn.children("wall_off")){int id=wv.attribute("voxel").as_int(-1);need(id>=0&&id<2500&&wallw[id]==1.0,"Wall_voxel");wallw[id]=0.0;}}SerialTransport transport(dt,ge,gw,plasma/SerialTransport::SECT,Vnode,node_map,wallw,VAQ);const double beta=item.attribute("o2_buffer").as_double(vc.attribute("o2_buffer").as_double(0.));const double betaF=item.attribute("o2_buffer_flow").as_double(beta);need(betaF>=0,"O2_flow_buffer");SerialTransport transport_o2(dt,ge,gw,plasma/SerialTransport::SECT*(1+betaF),Vnode*(1+beta),node_map,wallw,VAQ);const int LBP=item.attribute("local_pool").as_int(0);std::vector<int> mnode(SerialTransport::K,0);for(int v=0;v<2500;++v)++mnode[node_map[v]];double lbp_roundoff=0,lbp_max_draw=0;
    BinarySink states(output+"/states.f64"+suffix,zip),oxy(output+"/vessel.f64"+suffix,zip),fluxes(output+"/fluxes.f64"+suffix,zip);std::ofstream ledger(output+"/ledger.csv");std::vector<double> tumor_cells(2500,0.);int TF=-1;double TQ=0,TK=0;std::ofstream tumor_log;{auto tn=cfg.child("tumor_sink");if(tn){std::string fn=tn.attribute("field").value();for(int f=0;f<NF;++f)if(fields[f].f.name==fn)TF=f;need(TF>=0,"Tumor_field");TQ=tn.attribute("qmax_pmol_h_per_cell").as_double(-1);TK=tn.attribute("Km_mM").as_double(-1);need(TQ>0&&TK>0,"Tumor_kinetics");for(auto tv:tn.children("voxel")){int id=tv.attribute("id").as_int(-1);double n=tv.attribute("cells").as_double(-1);need(id>=0&&id<2500&&n>0&&tumor_cells[id]==0,"Tumor_voxel");tumor_cells[id]=n;}tumor_log.open(output+"/tumor.csv");tumor_log<<"step,uptake_pmol,C_min_mM,C_max_mM\n"<<std::setprecision(17);}}
    std::unique_ptr<TumorLP> TN;std::vector<int> TNV;std::vector<double> TNC;std::vector<std::pair<int,int>> TNMAP;
    int TN_SER=-1,TN_LAC=-1,TN_START=0,TN_O2=-1,TN_BIO=-1,TN_PGCD=-1,TN_GLC=-1,TN_O2_EX=-1;
    double TN_G=0,TN_LACFIX=0,TN_K=0,TN_OCR=0,TN_BIOREW=0;bool TN_LACFREE=false;long long tumor_calls=0;std::unique_ptr<BinarySink> tflux;std::ofstream tlog,tgrowth_log;
    {auto tn=cfg.child("tumor_network");if(tn){
        need(TF<0,"Tumor_sink_and_network_exclusive");
        TN.reset(new TumorLP(tn.attribute("file").value()));
        TN_G=tn.attribute("gDW_ng_per_cell").as_double(-1);TN_K=tn.attribute("serine_Km_mM").as_double(-1);TN_START=tn.attribute("start_step").as_int(0);TN_OCR=tn.attribute("o2_forced_mmol_gDW_h").as_double(0);
        need(std::isfinite(TN_OCR)&&TN_OCR>=0,"Tumor_o2_forced");need(TN_G>0&&TN_K>0&&TN_START>=0,"Tumor_network_params");
        TN_LAC=TN->index(tn.attribute("lactate_reaction").value());
        TN_LACFREE=tn.attribute("lactate_free").as_bool(false);
        if(!TN_LACFREE){TN_LACFIX=tn.attribute("lactate_fixed").as_double(NAN);need(std::isfinite(TN_LACFIX)&&TN_LACFIX>=TN->lb[TN_LAC]&&TN_LACFIX<=TN->ub[TN_LAC],"Tumor_lactate_fixed");}
        TN_BIOREW=tn.attribute("biomass_reward").as_double(0.0);need(std::isfinite(TN_BIOREW)&&TN_BIOREW>=0.0,"Tumor_biomass_reward");
        if(TN_BIOREW>0.0){
            std::string br=tn.attribute("biomass_reaction").as_string("R_biomass_reaction");
            TN_BIO=TN->index(br);TN->set_biomass_reward(TN_BIO,TN_BIOREW);
            TN_PGCD=TN->index("R_PGCD");TN_GLC=TN->index("R_EX_glc_e");TN_O2_EX=TN->index("R_EX_o2_e");
            tgrowth_log.open(output+"/tumor_growth.csv");
            tgrowth_log<<"step,voxels,mu_mean,mu_min,mu_max,pgcd_mean,ser_uptake_mean,o2_uptake_mean,glc_uptake_mean,lac_export_mean\n"<<std::setprecision(17);
        }
        for(auto mp:tn.children("map")){int j=TN->index(mp.attribute("reaction").value());std::string fn=mp.attribute("field").value();int fi=-1;for(int f=0;f<NF;++f)if(fields[f].f.name==fn)fi=f;need(fi>=0,"Tumor_map_field");for(auto& pr:TNMAP)need(pr.first!=j&&pr.second!=fi,"Tumor_map_unique");TNMAP.push_back({j,fi});if(fn=="serine")TN_SER=j;}
        need(TN_SER>=0,"Tumor_map_serine");
        if(TN_OCR>0){TN_O2=TN->index(tn.attribute("o2_reaction").value());bool mapped=false;for(auto& pr:TNMAP)if(pr.first==TN_O2)mapped=true;need(mapped,"Tumor_o2_forced_unmapped");need(-TN_OCR>=TN->lb[TN_O2],"Tumor_o2_forced_bound");std::cout<<"tumor_o2_forced="<<TN_OCR<<std::endl;}
        std::vector<int> seen(2500,0);for(auto tv:tn.children("voxel")){int id=tv.attribute("id").as_int(-1);double nc=tv.attribute("cells").as_double(-1);need(id>=0&&id<2500&&nc>0&&!seen[id],"Tumor_network_voxel");seen[id]=1;TNV.push_back(id);TNC.push_back(nc);}
        need(!TNV.empty(),"Tumor_network_empty");
        tflux.reset(new BinarySink(output+"/tumor_fluxes.f64"+suffix,zip));
        tlog.open(output+"/tumor_network.csv");tlog<<"step,voxels,objective_sum,net_pmol_by_field...,serine_C_min_mM\n"<<std::setprecision(17);
        std::cout<<"tumor_network n="<<TN->n<<" voxels="<<TNV.size()<<" maps="<<TNMAP.size()<<" start_step="<<TN_START<<" biomass_reward="<<TN_BIOREW<<" lactate_free="<<TN_LACFREE<<" wall_off="<<std::count(wallw.begin(),wallw.end(),0.0)<<std::endl;
    }}
    ledger<<"step,field,incoming_pmol,outgoing_pmol,metabolic_delta_pmol,ledger_error_pmol,transport_residual_pmol,LP_calls,scheduler_calls,passive_checks,writer_calls,scheduler_field_drift_pmol\n"<<std::setprecision(17);
    Matrix terminal_available;std::ofstream cadence(output+"/cadence.csv");cadence<<"step,phenotype_calls,mechanics_calls\n";
    long long calls=0,accepted=0,source_calls=0,scheduler_calls=0,clock_ticks=0,o2_drained_total=0;double max_field_drift=0,o2_min_tissue_mM=1e300,o2_max_mono_res_pmol=0.;PhysiCell_globals.current_time=0;
    for(int step=0;step<steps;++step){timing.mark("snapshot");double dt_time=step*dt;need(PhysiCell_globals.current_time==dt_time,"Clock");std::vector<double> inc(NF,0.),outg(NF,0.),res(NF,0.),delta(NF,0.),errf(NF,0.);
        auto accepted_fields=actual_fields();auto accepted_flux=actual_flux();auto accepted_vessel=vessel;
        timing.mark("transport");auto available=q;vessel_prop=vessel;{std::vector<double> c_old(2500),c_new,b_new;for(int f=(O2_MONO?1:0);f<NF;++f){for(int v=0;v<2500;++v)c_old[v]=q[v][f]/VAQ;(f==0?transport_o2:transport).advance(c_old,vessel[f],Cin[f],c_new,b_new,inc[f],outg[f],res[f]);for(int v=0;v<2500;++v)available[v][f]=c_new[v]*VAQ;vessel_prop[f]=b_new;}}++source_calls;Matrix avail_lp=available;if(LBP)for(int v=0;v<2500;++v)for(int f=(O2_MONO?1:0);f<NF;++f)avail_lp[v][f]+=wallw[v]*((f==0?Vnode*(1+beta):Vnode)*vessel_prop[f][node_map[v]]/mnode[node_map[v]]);
        if(O2_MONO){auto bmin_o2=transport_o2.compute_b_min(vessel[0],Cin[0]);for(int v=0;v<2500;++v)avail_lp[v][0]=q[v][0]+dt*(gw*wallw[v])*bmin_o2[node_map[v]];}
        timing.mark("tumor_lp");std::vector<double> tumor_u(2500,0.);double tumor_step=0,tumor_cmin=1e300,tumor_cmax=0;if(TF>=0)for(int v=0;v<2500;++v)if(tumor_cells[v]>0){double C=available[v][TF]/VAQ;double u=tumor_cells[v]*TQ*C/(TK+C)*dt/60;double reserve=available[v][TF]>0?std::min(1e-12,available[v][TF]*.5):0;need(u<=available[v][TF]-reserve+1e-15&&u>=0,"Tumor_draw_no_repair");tumor_u[v]=u;avail_lp[v][TF]-=u;tumor_step+=u;tumor_cmin=std::min(tumor_cmin,C);tumor_cmax=std::max(tumor_cmax,C);}
        Matrix tumor_amt;bool tumor_fail=false;int tumor_failed=-1;std::vector<double> trow,tsum(NF,0.);double tobj=0,tsmin=1e300;
        double g_mu_sum=0,g_mu_min=1e300,g_mu_max=-1e300,g_pgcd_sum=0,g_ser_sum=0,g_o2_sum=0,g_glc_sum=0,g_lac_sum=0;
        bool tn_on=TN&&step>=TN_START;
        if(tn_on){
            tumor_amt.assign(2500,std::vector<double>(NF,0.));trow.reserve(TNV.size()*TN->n);
            for(size_t t=0;t<TNV.size();++t){
                int v=TNV[t];double per=TNC[t]*TN_G*dt/60;auto lo=TN->lb,hi=TN->ub;
                for(auto& pr:TNMAP){int j=pr.first,f=pr.second;double av=(O2_MONO&&f==0)?avail_lp[v][0]:available[v][f];double reserve=av>0?std::min(1e-12,av*.5):0;double cap=std::max(0.,av-reserve)/per;double l=lo[j];if(j==TN_SER){double C=av/VAQ;l=l*C/(TN_K+C);tsmin=std::min(tsmin,C);}lo[j]=std::max(l,-cap);if(j==TN_O2){double r=std::min(TN_OCR,cap);hi[j]=std::min(hi[j],-r);}}
                if(!TN_LACFREE){lo[TN_LAC]=TN_LACFIX;hi[TN_LAC]=TN_LACFIX;}
                auto ans=TN->solve_voxel(v,lo,hi,use_tumor_cache);++tumor_calls;
                if(!ans.ok){tumor_fail=true;tumor_failed=v;break;}
                tobj+=ans.objective;trow.insert(trow.end(),ans.v.begin(),ans.v.end());
                if(TN_BIOREW>0.0){
                    double mu=ans.v[TN_BIO];g_mu_sum+=mu;g_mu_min=std::min(g_mu_min,mu);g_mu_max=std::max(g_mu_max,mu);
                    g_pgcd_sum+=ans.v[TN_PGCD];g_ser_sum+=ans.v[TN_SER];g_o2_sum+=ans.v[TN_O2_EX];g_glc_sum+=ans.v[TN_GLC];g_lac_sum+=ans.v[TN_LAC];
                }
                for(auto& pr:TNMAP){double a=ans.v[pr.first]*per;tumor_amt[v][pr.second]=a;tsum[pr.second]+=a;if(a<0){double av=(O2_MONO&&pr.second==0)?avail_lp[v][0]:available[v][pr.second];double reserve=av>0?std::min(1e-12,av*.5):0;need(-a<=av-reserve+1e-12,"Tumor_network_draw_no_repair");avail_lp[v][pr.second]+=a;}}
            }
        }
        timing.mark("kinetic_exchange");if(KF>=0){double js=0,jp=0,jn=0;for(int c=0;c<NHOST;++c){double C=available[vox[c]][KF]/VAQ;double J=KE[c]-KP[c]*C;double Jlo=(KSAT&&KE[c]>0.)?(-KP[c]*C):J;need(std::isfinite(J)&&std::isfinite(Jlo)&&Jlo<=J,"Kinetic_finite");lower[c][KJ]=Jlo;upper[c][KJ]=J;auto mh=static_cast<CoordinatedHost*>((*all_cells)[c]->phenotype.intracellular);mh->sbml_model.reactions[KJ]->setLowerBound(Jlo);mh->sbml_model.reactions[KJ]->setUpperBound(J);js+=J;if(J>0)jp+=J;else jn+=J;}if(!klog.is_open()){klog.open(output+"/kinetic.csv");klog<<"step,J_sum,J_export_sum,J_uptake_sum\n"<<std::setprecision(17);}klog<<step<<","<<js<<","<<jp<<","<<jn<<"\n";klog.flush();}timing.mark("joint_lp_including_assembly_and_certificates");Matrix selected(NHOST,std::vector<double>(NR,0));bool ok=true;int failed=-1;if(tumor_fail){ok=false;failed=tumor_failed;}
        for(int v=0;v<2500&&ok;++v){if(members[v].empty())continue;auto& problem=*templates.at(members[v].size());auto answer=use_cache?cached_select(problem,lp,v,members[v],lower,upper,avail_lp[v]):problem.solve(lp,members[v],lower,upper,avail_lp[v]);++calls;if(!answer.ok){ok=false;failed=v;break;}for(size_t k=0;k<members[v].size();++k)selected[members[v][k]]=answer.cells[k];}
        timing.mark("stock_validation");if(!ok||(reject&&step==1)){
            auto current=actual_fields();auto currentflux=actual_flux();need(current==accepted_fields&&currentflux==accepted_flux&&vessel==accepted_vessel&&scheduler_calls==accepted&&clock_ticks==accepted&&PhysiCell_globals.current_time==dt_time,"Atomic_precommit_rejection");
            std::ofstream a(output+"/rejected_fields.f64",std::ios::binary),b(output+"/rejected_fluxes.f64",std::ios::binary),d(output+"/rejected_available.f64",std::ios::binary);raw(a,current);raw(b,currentflux);raw(d,available);std::ofstream ox(output+"/rejected_vessel.f64",std::ios::binary);raw(ox,vessel);
            states.finish();oxy.finish();fluxes.finish();if(TN)tflux->finish();
            std::ofstream f(output+"/rejection.json");f<<"{\"kind\":\""<<(ok?"injected_coordinator_rejection":(tumor_fail?"tumor_LP_infeasible":"local_LP_infeasible"))<<"\",\"LP_calls\":"<<calls<<",\"failed_voxel\":"<<failed<<",\"commits\":"<<accepted<<",\"scheduler_calls\":"<<scheduler_calls<<",\"clock_ticks\":"<<clock_ticks<<",\"source_proposals\":"<<source_calls<<",\"setup_initialSolve_calls\":"<<setup_initial_solve_calls<<"}\n";
            cache_report(templates,use_cache,calls,output+"/cache.json");
            if(TN)TN->cache_report(use_tumor_cache,output+"/tumor_cache.json");
            std::cout<<"Rejected entire uncommitted transaction; no repair"<<std::endl;return 42;
        }
        if(steps==201&&step==steps-1)terminal_available=available;
        auto next=available;Matrix gross(2500,std::vector<double>(NF,0));
        for(int c=0;c<NHOST;++c)for(int f=0;f<NF;++f){double d=selected[c][fields[f].f.column]*.12*dt/60;next[vox[c]][f]+=d;gross[vox[c]][f]+=std::max(0.,-d);delta[f]+=d;}
        if(TF>=0)for(int v=0;v<2500;++v)if(tumor_u[v]>0){next[v][TF]-=tumor_u[v];delta[TF]-=tumor_u[v];}if(tn_on)for(int v:TNV)for(int f=0;f<NF;++f)if(tumor_amt[v][f]!=0){next[v][f]+=tumor_amt[v][f];delta[f]+=tumor_amt[v][f];}
        std::vector<std::vector<double>> node_deficit(NF,std::vector<double>(SerialTransport::K,0.));
        if(O2_MONO){
            std::vector<double> c_old_o2(2500),dq_o2(2500),c_new_o2,b_new_o2;
            for(int v=0;v<2500;++v){
                double reserve=avail_lp[v][0]>0?std::min(1e-12,avail_lp[v][0]*.5):0;
                need(gross[v][0]<=avail_lp[v][0]-reserve+1e-12,"Gross_O2_monolithic_no_repair");
                c_old_o2[v]=q[v][0]/VAQ;dq_o2[v]=next[v][0]-q[v][0];
            }
            transport_o2.advance_source(c_old_o2,vessel[0],Cin[0],dq_o2,c_new_o2,b_new_o2,inc[0],outg[0],res[0]);
            for(int v=0;v<2500;++v){
                if(c_new_o2[v]<=0.)++o2_drained_total;
                o2_min_tissue_mM=std::min(o2_min_tissue_mM,c_new_o2[v]);
                next[v][0]=c_new_o2[v]*VAQ;
            }
            vessel_prop[0]=b_new_o2;o2_max_mono_res_pmol=std::max(o2_max_mono_res_pmol,res[0]);
        }
        for(int v=0;v<2500;++v)for(int f=(O2_MONO?1:0);f<NF;++f){double reserve=avail_lp[v][f]>0?std::min(1e-12,avail_lp[v][f]*.5):0;need(gross[v][f]<=avail_lp[v][f]-reserve+1e-12,"Gross_stock_no_repair");if(next[v][f]<0){need(LBP==1,"Negative_tissue_without_local_pool");need(wallw[v]>0,"Avascular_negative_no_pool");node_deficit[f][node_map[v]]+=-next[v][f];next[v][f]=0;}}
        for(int f=(O2_MONO?1:0);f<NF;++f)for(int k=0;k<SerialTransport::K;++k){double Veff=(f==0?Vnode*(1+beta):Vnode);double amount=Veff*vessel_prop[f][k]-node_deficit[f][k];lbp_max_draw=std::max(lbp_max_draw,node_deficit[f][k]);if(amount<0){need(amount>-1e-12,"Negative_node_after_local_pool");lbp_roundoff=std::max(lbp_roundoff,-amount);amount=0;}vessel_prop[f][k]=amount/Veff;}
        for(int f=0;f<NF;++f){long double before=0,after=0;for(int v=0;v<2500;++v){before+=q[v][f];after+=next[v][f];}for(int k=0;k<SerialTransport::K;++k){before+=(f==0?Vnode*(1+beta):Vnode)*vessel[f][k];after+=(f==0?Vnode*(1+beta):Vnode)*vessel_prop[f][k];}errf[f]=double(after-before)-inc[f]+outg[f]-delta[f];need(std::abs(errf[f])<1e-9,"Global_ledger_per_field");}

        timing.mark("commit");
        for(int c=0;c<NHOST;++c){auto m=static_cast<CoordinatedHost*>((*all_cells)[c]->phenotype.intracellular);for(int j=0;j<NR;++j)m->sbml_model.reactions[j]->setFluxValue(selected[c][j]);}
        for(int v=0;v<2500;++v)for(int f=0;f<NF;++f)microenvironment(v)[fields[f].density]=next[v][f]/VAQ;
        auto snapshot=actual_fields();timing.mark("scheduler");++scheduler_calls;container->update_all_cells(dt_time,DTP,DTM,dt);timing.mark("post_scheduler_validation");auto measured=actual_fields();
        need(phenotypes==((long long)NHOST)*(1+step/RP)&&mechanics==((long long)NHOST)*(1+step/RM),"Horizon_aware_counts");
        for(int v=0;v<2500;++v)max_field_drift=std::max(max_field_drift,diff(snapshot[v],measured[v]));need(max_field_drift<=1e-12,"Scheduler_field_invariance");
        auto applied=actual_flux();need(applied==selected,"Scheduler_flux_invariance");
        need(all_cells->size()==NHOST&&container->num_divisions_in_current_step==0&&container->num_deaths_in_current_step==0,"No_host_loss");
        for(int c=0;c<NHOST;++c){auto cell=(*all_cells)[c];auto a=identity[c];need(pc[c]==1+step/RP&&mc[c]==1+step/RM,"Individual_callback_counts");need(cell->ID==c&&cell->position[0]==a[0]&&cell->position[1]==a[1]&&cell->position[2]==a[2]&&cell->get_current_voxel_index()==vox[c]&&cell->phenotype.volume.total==a[3]&&!cell->phenotype.death.dead&&models.count(cell->phenotype.intracellular)==1,"Host_model_invariance");auto m=static_cast<CoordinatedHost*>(cell->phenotype.intracellular);for(int j=0;j<NR;++j)need(m->sbml_model.reactions[j]->getLowerBound()==lower[c][j]&&m->sbml_model.reactions[j]->getUpperBound()==upper[c][j],"Scheduler_bound_invariance");}
        timing.mark("binary_output");raw(states,q);raw(states,available);raw(states,next);raw(oxy,vessel_prop);raw(fluxes,applied);
        if(tn_on){
            raw(*tflux,trow);tlog<<step<<","<<TNV.size()<<","<<tobj;for(int f=0;f<NF;++f)tlog<<","<<tsum[f];tlog<<","<<tsmin<<"\n";tlog.flush();
            if(TN_BIOREW>0.0){double nt=(double)TNV.size();tgrowth_log<<step<<","<<TNV.size()<<","<<(g_mu_sum/nt)<<","<<g_mu_min<<","<<g_mu_max<<","<<(g_pgcd_sum/nt)<<","<<(g_ser_sum/nt)<<","<<(g_o2_sum/nt)<<","<<(g_glc_sum/nt)<<","<<(g_lac_sum/nt)<<"\n";tgrowth_log.flush();}
        }
        timing.mark("bookkeeping_and_logs");q.swap(next);vessel.swap(vessel_prop);++accepted;PhysiCell_globals.current_time=(step+1)*dt;++clock_ticks;
        if(KSAT&&KF>=0){if(!sreal_log.is_open()){sreal_log.open(output+"/serine_realized.csv");sreal_log<<"step,v_ser_sum,v_ser_export_sum,v_ser_uptake_sum,n_ring_active,n_ring_saturated\n"<<std::setprecision(17);}double vs=0,vp=0,vn=0;int nact=0,nsat=0;for(int c=0;c<NHOST;++c){double v=selected[c][KJ];vs+=v;if(v>0)vp+=v;else vn+=v;if(KE[c]>0.){++nact;if(v<upper[c][KJ]-1e-7)++nsat;}}sreal_log<<step<<","<<vs<<","<<vp<<","<<vn<<","<<nact<<","<<nsat<<"\n";sreal_log.flush();}
        for(int f=0;f<NF;++f)ledger<<step<<','<<fields[f].f.name<<','<<inc[f]<<','<<outg[f]<<','<<delta[f]<<','<<errf[f]<<','<<res[f]<<','<<calls<<','<<scheduler_calls<<','<<passive_checks<<','<<writers<<','<<max_field_drift<<'\n';ledger.flush();if(TF>=0){tumor_log<<step<<','<<tumor_step<<','<<tumor_cmin<<','<<tumor_cmax<<'\n';tumor_log.flush();}
        cadence<<step<<','<<phenotypes<<','<<mechanics<<'\n';cadence.flush();
        std::cout<<label<<" step="<<accepted<<" jointLP="<<calls<<std::endl;
    }
    timing.mark("terminal_cold_reference");
    if(steps==201){auto applied=actual_flux();Matrix ref(NHOST,std::vector<double>(NR));double err=0;int checked=0;
        for(int v=0;v<2500;++v){if(members[v].empty())continue;auto a=templates.at(members[v].size())->solve(lp,members[v],lower,upper,terminal_available[v]);need(a.ok,"Terminal_cold_feasible");++checked;double obj=0;
            for(size_t k=0;k<members[v].size();++k){ref[members[v][k]]=a.cells[k];for(double x:applied[members[v][k]])obj+=std::abs(x)/members[v].size();}err=std::max(err,std::abs(obj-a.primary));need(std::abs(obj-a.primary)<2e-6,"Terminal_objective");}
        BinarySink f(output+"/terminal_fluxes.f64.gz",true);raw(f,ref);f.finish();std::ofstream r(output+"/terminal_reference.json");r<<std::setprecision(17)<<"{\"LP_calls\":"<<checked<<",\"objective_difference\":"<<err<<"}\n";}
    timing.mark("final_summary");need(calls==(long long)OCC*steps&&passive_checks==NHOST*(steps-1)&&writers==NHOST*steps&&unexpected_updates==0&&phenotypes==((long long)NHOST)*(1+(steps-1)/RP)&&mechanics==((long long)NHOST)*(1+(steps-1)/RM),"Scheduler_counts");
    struct rusage usage;need(getrusage(RUSAGE_SELF,&usage)==0,"RSS");
    timing.mark("sink_close");states.finish();oxy.finish();fluxes.finish();if(TN)tflux->finish();timing.mark("completion_summary");{std::ofstream lb(output+"/lbp.json");lb<<std::setprecision(17)<<"{\"local_pool\":"<<LBP<<",\"max_node_draw_pmol\":"<<lbp_max_draw<<",\"max_roundoff_reset_pmol\":"<<lbp_roundoff<<"}\n";}
    {std::ofstream om(output+"/o2_monolithic.json");om<<std::setprecision(17)<<"{\"enabled\":"<<(O2_MONO?"true":"false")<<",\"o2_drained_voxels_total\":"<<o2_drained_total<<",\"min_tissue_O2_uM\":"<<(O2_MONO?o2_min_tissue_mM*1e3:-1.)<<",\"max_residual_pmol\":"<<o2_max_mono_res_pmol<<"}\n";}
    std::ofstream summary(output+"/summary.json");summary<<std::setprecision(17)<<"{\"status\":\"completed\",\"accepted_steps\":"<<accepted<<",\"joint_LP_calls\":"<<calls<<",\"setup_initialSolve_calls\":"<<setup_initial_solve_calls<<",\"agents\":"<<NHOST<<",\"individual_models\":"<<NHOST<<",\"unique_reactions\":"<<NHOST*NR<<",\"unique_metabolites\":"<<NHOST*NM<<",\"scheduler_calls\":"<<scheduler_calls<<",\"clock_ticks\":"<<clock_ticks<<",\"source_proposals\":"<<source_calls<<",\"passive_checks\":"<<passive_checks<<",\"unexpected_updates\":"<<unexpected_updates<<",\"writer_calls\":"<<writers<<",\"scheduler_field_drift_pmol\":"<<max_field_drift<<",\"writer_drift_pmol\":"<<writer_drift<<",\"peak_RSS_kB\":"<<usage.ru_maxrss<<"}\n";
    summary.close();cache_report(templates,use_cache,calls,output+"/cache.json");if(TN)TN->cache_report(use_tumor_cache,output+"/tumor_cache.json");timing.mark("final_evidence_flush");ledger.flush();timing.mark("cache_destruction");templates.clear();timing.finish(output+"/profile.json");
    if(default_mode){
        std::cout<<"Raw results are in output/raw. Converting to PhysiCell output (viewable in PhysiCell Studio)..."<<std::endl;
        const char* pyenv=std::getenv("PY");std::string cmd=std::string(pyenv?pyenv:"python3")+" scripts/export_physicell.py --run output/raw --control "+default_config+" --out output";
        if(std::system(cmd.c_str())!=0)std::cout<<"Conversion failed (needs numpy, pandas, scipy, cobra; try 'make deps'). Retry with: "<<cmd<<std::endl;
    }
    return 0;
}catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}}
