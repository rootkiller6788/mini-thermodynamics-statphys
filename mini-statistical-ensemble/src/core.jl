# core.jl -- StatisticalEnsemble 子模块
# 参考: MIT 8.044 / Pathria Ch.1-4

const K_B = 1.380649e-23
const H_PLANCK = 6.62607015e-34
const HBAR = 1.054571817e-34
const C_LIGHT = 299792458.0
const M_E = 9.1093837e-31

boltzmann_entropy(Omega) = K_B * log(max(Omega,1.0))
canonical_partition(beta, E, g=nothing) = sum((g===nothing?ones(length(E)):g).*exp.(-beta.*E))
canonical_energy(beta, E, g=nothing) = begin gg=(g===nothing?ones(length(E)):g); Z=sum(gg.*exp.(-beta.*E)); sum(gg.*E.*exp.(-beta.*E))/Z end
canonical_free_energy(Z, beta) = -log(max(Z,1e-300))/beta
canonical_entropy(beta, U, Z) = K_B * (log(max(Z,1e-300)) + beta*U)
equipartition(dof, T) = 0.5*dof*K_B*T
most_probable_speed(m, T) = sqrt(2K_B*T/m)
mean_speed(m, T) = sqrt(8K_B*T/(pi*m))
rms_speed(m, T) = sqrt(3K_B*T/m)
thermal_wavelength(m, T) = H_PLANCK/sqrt(2pi*m*K_B*T)
translational_partition_3D(V, m, beta) = V/thermal_wavelength(m,1/(K_B*beta))^3
function sackur_tetrode(N, V, m, T); lam=thermal_wavelength(m,T); N*K_B*(log(V/(N*lam^3))+2.5) end
chemical_potential_classical(n, m, T) = K_B*T*log(n*thermal_wavelength(m,T)^3)
maxwell_speed_pdf(v, m, T) = 4*pi*(m/(2pi*K_B*T))^1.5 .* v.^2 .* exp.(-m*v.^2/(2K_B*T))
