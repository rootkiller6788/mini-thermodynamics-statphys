# core.jl -- PhaseTransition 子模块
# 参考: MIT 8.044 / Pathria Ch.11-12 / Landau

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

landau_F(phi,a,b,T,Tc)=0.5a*(T-Tc)*phi^2+0.25b*phi^4
landau_phi_eq(a,b,T,Tc)=T<Tc?sqrt(a*(Tc-T)/b):0.0
landau_chi(a,T,Tc)=T>Tc?1/(a*(T-Tc)):1/(2a*(Tc-T))
landau_DC_V(a,Tc,b)=a^2*Tc/(2b)
mf_exponents()=(alpha=0.0,beta=0.5,gamma=1.0,delta=3.0,nu=0.5,eta=0.0)
ising_1d_Z(N,J,beta)=2.0^N*cosh(beta*J)^(N-1)
ising_1d_xi(J,beta)= (t=tanh(beta*J); 0<t<1 ? -1/log(t) : Inf)
ising_2d_Tc(J)=2J/(K_B*log(1+sqrt(2)))
ising_2d_m(T,Tc,m0=1.0)=T<Tc?m0*(1-T/Tc)^0.125:0.0
mf_Tc(z,J)=z*J/K_B
mf_m(T,Tc,m0=1.0)=T<Tc?m0*sqrt(3*(1-T/Tc)):0.0
curie_weiss(T,Tc,C)=C/(T-Tc)
rushbrooke(a,b,g)=isapprox(a+2b+g,2.0)
correlation_xi(T,Tc,xi0,nu)=xi0*abs(T-Tc)^(-nu)
ginzburg(a,b,xi0,Tc,d=3)=b^2/(a^4*xi0^(2d)*Tc^2)
