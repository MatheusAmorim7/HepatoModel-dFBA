// Protocolo TB: copia de tumor_lp.h (TC/AQD/NR) com recompensa opcional de biomassa (biomass_reward).
// Quando bio_reward == 0 (padrao), executa o caminho original identico bit a bit.
#pragma once
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>
struct TumorAnswer{bool ok=false;double objective=0;std::vector<double> v;};
struct TumorCache{ClpSimplex solver;std::vector<double> lo,hi;};
struct TumorLP{
    int n=0,m=0;std::vector<std::string> ids;std::vector<double> lb,ub;std::vector<std::vector<std::pair<int,double>>> rows;
    CoinPackedMatrix matrix{false,0,0};std::vector<double> rl,rh,cost;
    mutable std::map<int,std::unique_ptr<TumorCache>> cache;
    mutable long long calls=0,builds=0,hits=0,iterations=0;
    explicit TumorLP(const std::string& path){
        std::ifstream in(path);need(in.good(),"Tumor_network_file");in>>n>>m;need(n>0&&m>0,"Tumor_network_shape");
        ids.resize(n);lb.resize(n);ub.resize(n);for(int j=0;j<n;++j){in>>ids[j]>>lb[j]>>ub[j];need(in.good()&&lb[j]<=ub[j],"Tumor_network_bounds");}
        int nnz=0;in>>nnz;need(nnz>0,"Tumor_network_nnz");rows.assign(m,{});
        for(int k=0;k<nnz;++k){int i,j;double s;in>>i>>j>>s;need(in&&i>=0&&i<m&&j>=0&&j<n&&std::isfinite(s),"Tumor_network_triplet");rows[i].push_back({j,s});}
        matrix.setDimensions(0,2*n);cost.assign(2*n,0);for(int j=0;j<n;++j)cost[n+j]=1;
        for(auto& r:rows){CoinPackedVector row;for(auto p:r)row.insert(p.first,p.second);matrix.appendRow(row);rl.push_back(0);rh.push_back(0);}
        for(int sign:{1,-1})for(int j=0;j<n;++j){CoinPackedVector row;row.insert(j,sign);row.insert(n+j,-1);matrix.appendRow(row);rl.push_back(-INF);rh.push_back(0);}
    }
    int index(const std::string& id) const{for(int j=0;j<n;++j)if(ids[j]==id)return j;need(false,"Tumor_reaction_id");return -1;}
    void set_biomass_reward(int col,double rew){need(col>=0&&col<n&&std::isfinite(rew)&&rew>=0.0&&cache.empty(),"Tumor_biomass_reward_setup");if(rew>0.0)cost[col]=-rew;}
    TumorAnswer solve(const std::vector<double>& lo_v,const std::vector<double>& hi_v) const{
        std::vector<double> lo(2*n,0),hi(2*n,INF);for(int j=0;j<n;++j){need(lo_v[j]<=hi_v[j],"Tumor_bound_order");lo[j]=lo_v[j];hi[j]=hi_v[j];}
        ClpSimplex p;p.setLogLevel(0);p.setPrimalTolerance(1e-10);p.setDualTolerance(1e-10);
        p.loadProblem(matrix,lo.data(),hi.data(),cost.data(),rl.data(),rh.data());p.setOptimizationDirection(1);p.dual();
        ++calls;++builds;iterations+=p.numberIterations();
        TumorAnswer a;if(!p.isProvenOptimal()){need(p.isProvenPrimalInfeasible(),"Unclassified_tumor_solver_failure");return a;}
        a.ok=true;a.objective=p.objectiveValue();auto x=p.primalColumnSolution();a.v.assign(x,x+n);
        for(int j=0;j<n;++j)need(std::isfinite(a.v[j])&&a.v[j]>=lo[j]-2e-7&&a.v[j]<=hi[j]+2e-7,"Tumor_bound_certificate");
        for(auto& r:rows){long double s=0;for(auto q:r)s+=q.second*a.v[q.first];need(std::abs((double)s)<2e-7,"Tumor_Sv_certificate");}
        return a;
    }
    TumorAnswer solve_voxel(int voxel,const std::vector<double>& lo_v,const std::vector<double>& hi_v,bool warm) const{
        if(!warm)return solve(lo_v,hi_v);
        for(int j=0;j<n;++j)need(lo_v[j]<=hi_v[j],"Tumor_bound_order");
        TumorCache* entry=nullptr;
        auto it=cache.find(voxel);
        if(it!=cache.end()){
            entry=it->second.get();
            for(int j=0;j<n;++j){
                if(entry->lo[j]!=lo_v[j]||entry->hi[j]!=hi_v[j]){
                    entry->solver.setColumnBounds(j,lo_v[j],hi_v[j]);
                    entry->lo[j]=lo_v[j];entry->hi[j]=hi_v[j];
                }
            }
            ++hits;
        }else{
            std::unique_ptr<TumorCache> fresh(new TumorCache());
            entry=fresh.get();entry->lo=lo_v;entry->hi=hi_v;
            std::vector<double> lo(2*n,0),hi(2*n,INF);
            for(int j=0;j<n;++j){lo[j]=lo_v[j];hi[j]=hi_v[j];}
            entry->solver.setLogLevel(0);entry->solver.setPrimalTolerance(1e-10);entry->solver.setDualTolerance(1e-10);
            entry->solver.loadProblem(matrix,lo.data(),hi.data(),cost.data(),rl.data(),rh.data());
            entry->solver.setOptimizationDirection(1);
            cache.emplace(voxel,std::move(fresh));
            ++builds;
        }
        auto& p=entry->solver;p.dual();++calls;iterations+=p.numberIterations();
        TumorAnswer a;if(!p.isProvenOptimal()){need(p.isProvenPrimalInfeasible(),"Unclassified_tumor_solver_failure");return a;}
        a.ok=true;a.objective=p.objectiveValue();auto x=p.primalColumnSolution();a.v.assign(x,x+n);
        for(int j=0;j<n;++j)need(std::isfinite(a.v[j])&&a.v[j]>=lo_v[j]-2e-7&&a.v[j]<=hi_v[j]+2e-7,"Tumor_bound_certificate");
        for(auto& r:rows){long double s=0;for(auto q:r)s+=q.second*a.v[q.first];need(std::abs((double)s)<2e-7,"Tumor_Sv_certificate");}
        return a;
    }
    void cache_report(bool enabled,const std::string& path) const{
        std::ofstream f(path);
        f<<"{\"enabled\":"<<(enabled?"true":"false")<<",\"calls\":"<<calls<<",\"builds\":"<<builds<<",\"hits\":"<<hits<<",\"iterations\":"<<iterations<<"}\n";
    }
};
