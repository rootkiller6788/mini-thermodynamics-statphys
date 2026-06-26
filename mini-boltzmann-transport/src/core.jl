# core.jl -- BoltzmannTransport 子模块
# 参考: MIT 8.044 / Ziman

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

rta_approximation(f,feq,tau)=-(f-feq)/tau
drude_conductivity(n,tau,m=9.109e-31,e=1.602e-19)=n*e^2*tau/m
electron_mobility(tau,m=9.109e-31,e=1.602e-19)=e*tau/m
hall_coefficient(n,e=1.602e-19)=-1/(n*e)
kinetic_thermal_cond(cv,v,l)=cv*v*l/3
mean_free_path(n,sigma)=1/(sqrt(2)*n*sigma)
collision_rate(n,sigma,vrel)=n*sigma*vrel
kinetic_viscosity(rho,v,l)=rho*v*l/3
kinetic_diffusion(v,l)=v*l/3
matthiessen_rule(rhos)=sum(rhos)
function bloch_gruneisen(T,TD,rho0,A); T<=0&&return rho0; x=range(1e-10,TD/T,500); integ=x.^5./((exp.(x).-1).*(1 .-exp.(-x))); dx=x[2]-x[1]; rho0+A*(T/TD)^5*sum(integ)*dx end
lorenz_number()=pi^2*K_B^2/(3*1.602e-19^2)
