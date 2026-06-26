# core.jl -- QuantumStatistics 子模块
# 参考: MIT 8.044 / Pathria Ch.6-9

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

fermi_dirac(E, mu, beta) = 1/(exp(beta*(E-mu))+1)
bose_einstein(E, mu, beta) = 1/(exp(beta*(E-mu))-1)
classical_limit(E, mu, beta) = exp(-beta*(E-mu))
fermi_energy_3D(n, m=9.1093837e-31) = HBAR^2/(2m)*(3*pi^2*n)^(2/3)
fermi_temperature(EF) = EF/K_B
fermi_momentum(n) = HBAR*(3*pi^2*n)^(1/3)
dos_3D_free(V, E, m=9.1093837e-31) = V/(2*pi^2)*(2m/HBAR^2)^1.5*sqrt(max(E,0))
bec_critical_temp(n, m) = (2*pi*HBAR^2/(m*K_B))*(n/2.612375)^(2/3)
bec_fraction(T, Tc) = T<Tc ? max(0.0,1-(T/Tc)^1.5) : 0.0
planck_occupation(omega, T) = 1/(exp(HBAR*omega/(K_B*T))-1)
stefan_boltzmann(T) = 5.670374419e-8*T^4
wien_displacement(T) = 2.898e-3/T
function debye_CV(T, TD, n=1.0, R=8.314); T<1e-10&&return 0.0; x=range(1e-10,TD/T,2000); dx=x[2]-x[1]; 9n*R*(T/TD)^3*sum(x.^4.*exp.(x)./(exp.(x).-1).^2)*dx end
function einstein_CV(T, TE, n=1.0, R=8.314); x=TE/T; 3n*R*x^2*exp(x)/(exp(x)-1)^2 end
sommerfeld_gamma(gEF) = pi^2/3*K_B^2*gEF
