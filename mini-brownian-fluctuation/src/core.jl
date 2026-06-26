# core.jl -- BrownianFluctuation 子模块
# 参考: MIT 8.044 / Einstein 1905

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

einstein_check(D,mu,T)=isapprox(D,mu*K_B*T,rtol=1e-8)
msd_1d(D,t)=2D*t
msd_3d(D,t)=6D*t
brownian_pdf(x,t,D)=exp.(-x.^2/(4D*t))/sqrt(4*pi*D*t)
function langevin_step(x,v,gamma,T,dt,m=1.0); sig=sqrt(2*gamma*K_B*T*dt); xi=sig*randn(); vn=v+(-gamma*v+xi)*dt/m; (x+vn*dt,vn) end
fluctuation_dissipation(gamma,T)=2*gamma*K_B*T
energy_variance(CV,T)=K_B*T^2*CV
stokes_einstein(D,T,eta)=K_B*T/(6*pi*eta*D)
nyquist_voltage(R,T,df)=4*K_B*T*R*df
nyquist_current(T,df,R)=4*K_B*T*df/R
function ornstein_uhlenbeck_msd(D,gamma,t); 2D*(t-(1-exp(-gamma*t))/gamma) end
function diffusion_from_msd(msd,t,dim=3); s=sum((t.-mean(t)).*(msd.-mean(msd)))/sum((t.-mean(t)).^2); s/(2dim) end
