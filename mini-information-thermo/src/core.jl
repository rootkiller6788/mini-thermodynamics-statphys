# core.jl -- InformationThermo 子模块
# 参考: MIT 8.044 / Jaynes / Landauer 1961

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

shannon_entropy_bits(p)= (p=p[p.>0]; -sum(p.*log2.(p)))
shannon_entropy_nats(p)= (p=p[p.>0]; -sum(p.*log.(p)))
gibbs_entropy(p)=K_B*shannon_entropy_nats(p)
maxent_uniform(n)=ones(n)/n
maxent_canonical(beta,E)= (Z=sum(exp.(-beta.*E)); exp.(-beta.*E)/Z)
landauer_energy(T=300.0)=K_B*T*log(2)
landauer_entropy()=K_B*log(2)
function mutual_info(p_xy); px=sum(p_xy,dims=2)[:]; py=sum(p_xy,dims=1)[:]; tot=0.0; for i in axes(p_xy,1),j in axes(p_xy,2); if p_xy[i,j]>0&&px[i]*py[j]>0; tot+=p_xy[i,j]*log2(p_xy[i,j]/(px[i]*py[j])); end; end; tot end
kl_divergence(p,q)= (m=(p.>0).&(q.>0); sum(p[m].*log.(p[m]./q[m])))
szilard_work(T=300.0)=K_B*T*log(2)
jarzynski_avg(W,beta)=mean(exp.(-beta.*W))
crooks_ratio(PfW,PrmW,beta,DF)=exp(beta*(PfW-DF))
info_second_law(W,T,DS)=W<=T*DS
