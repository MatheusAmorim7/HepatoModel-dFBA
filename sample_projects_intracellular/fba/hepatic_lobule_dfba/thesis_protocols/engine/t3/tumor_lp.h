// Protocolo T2: rede metabolica do tumor (MCF7 core, Zielinski 2017) resolvida por voxel tumoral, objetivo L1 (min sum|v|).
// Le o texto gerado por compile_mcf7.py. Sem estado entre passos. Requer need(), INF e os headers COIN/Clp ja incluidos.
#pragma once
#include <fstream>
#include <map>
#include <string>
#include <vector>
struct TumorAnswer{bool ok=false;double objective=0;std::vector<double> v;};
struct TumorLP{
    int n=0,m=0;std::vector<std::string> ids;std::vector<double> lb,ub;std::vector<std::vector<std::pair<int,double>>> rows;
    CoinPackedMatrix matrix{false,0,0};std::vector<double> rl,rh,cost;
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
    TumorAnswer solve(const std::vector<double>& lo_v,const std::vector<double>& hi_v) const{
        std::vector<double> lo(2*n,0),hi(2*n,INF);for(int j=0;j<n;++j){need(lo_v[j]<=hi_v[j],"Tumor_bound_order");lo[j]=lo_v[j];hi[j]=hi_v[j];}
        ClpSimplex p;p.setLogLevel(0);p.setPrimalTolerance(1e-10);p.setDualTolerance(1e-10);
        p.loadProblem(matrix,lo.data(),hi.data(),cost.data(),rl.data(),rh.data());p.setOptimizationDirection(1);p.dual();
        TumorAnswer a;if(!p.isProvenOptimal()){need(p.isProvenPrimalInfeasible(),"Unclassified_tumor_solver_failure");return a;}
        a.ok=true;a.objective=p.objectiveValue();auto x=p.primalColumnSolution();a.v.assign(x,x+n);
        for(int j=0;j<n;++j)need(std::isfinite(a.v[j])&&a.v[j]>=lo[j]-2e-7&&a.v[j]<=hi[j]+2e-7,"Tumor_bound_certificate");
        for(auto& r:rows){long double s=0;for(auto q:r)s+=q.second*a.v[q.first];need(std::abs((double)s)<2e-7,"Tumor_Sv_certificate");}
        return a;
    }
};
