/**
 * test_boltzmann.c -- Test suite for Boltzmann transport library
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "bt_types.h"
#include "bt_collision.h"
#include "bt_transport.h"
#include "bt_lattice.h"
#include "bt_quantum.h"
#include "bt_phonon.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(m) do { printf("FAILED: %s\n", m); return; } while(0)
#define ASSERT_TRUE(c, m) do { if (!(c)) { FAIL(m); } } while(0)
#define ASSERT_FEQ(a,b,tol,m) do { if (fabs((a)-(b))>(tol)) { \
    printf("FAILED: %s (%.6e vs %.6e)\n",m,a,b); return; } } while(0)

static void test_alloc(void) {
    TEST("bt_distribution_alloc");
    int Nr[]={10,5,1}, Nk[]={20,10,1};
    BTDistribution* d=bt_distribution_alloc(BT_DIM_2D,Nr,Nk);
    ASSERT_TRUE(d!=NULL,"alloc failed");
    ASSERT_TRUE(d->grid!=NULL,"grid null");
    bt_distribution_free(d); PASS();
}

static void test_grid(void) {
    TEST("bt_grid_alloc");
    int Nr[]={8,8,8},Nk[]={16,16,16};
    double rmin[]={0,0,0},rmax[]={1,1,1};
    double kmin[]={0,0,0},kmax[]={1e10,1e10,1e10};
    BTGrid* g=bt_grid_alloc(BT_DIM_3D,Nr,Nk,rmin,rmax,kmin,kmax);
    ASSERT_TRUE(g!=NULL,"grid null"); ASSERT_TRUE(g->dV>0,"dV<=0");
    bt_grid_free(g); PASS();
}

static void test_null(void) {
    TEST("null safety");
    bt_distribution_free(NULL); bt_grid_free(NULL);
    bt_lattice_free(NULL); bt_lbm_free(NULL);
    bt_phonon_distribution_free(NULL); bt_monte_carlo_free(NULL);
    PASS();
}

static void test_drude(void) {
    TEST("drude_conductivity");
    double s=drude_conductivity(8.5e28,2.7e-14,BT_ME,BT_E);
    ASSERT_TRUE(s>1e7&&s<1e8,"Cu cond wrong"); PASS();
}

static void test_wf(void) {
    TEST("wiedemann_franz");
    double L=wiedemann_franz_lorenz_number();
    ASSERT_FEQ(L,2.443e-8,1e-12,"Lorenz number"); PASS();
}

static void test_hall(void) {
    TEST("hall_coefficient");
    double RH=hall_coefficient(8.5e28,BT_E);
    ASSERT_TRUE(RH<0,"sign wrong"); ASSERT_FEQ(RH,-1/(8.5e28*BT_E),1e-20,"RH"); PASS();
}

static void test_mobility(void) {
    TEST("electron_mobility");
    double mu=electron_mobility(1e-13,BT_ME,BT_E);
    ASSERT_TRUE(mu>0,"mu<=0"); ASSERT_FEQ(mu,BT_E*1e-13/BT_ME,1e-20,"mu"); PASS();
}

static void test_matthiessen(void) {
    TEST("matthiessen_rule");
    double r[]={1,2,3}; ASSERT_FEQ(matthiessen_rule(r,3),6,1e-10,"sum"); PASS();
}

static void test_bloch(void) {
    TEST("bloch_gruneisen");
    ASSERT_FEQ(bloch_gruneisen_resistivity(0,300,1e-8,1e-7),1e-8,1e-15,"T=0");
    ASSERT_TRUE(bloch_gruneisen_resistivity(300,300,1e-8,1e-7)>1e-8,"T dep"); PASS();
}

static void test_maxwell(void) {
    TEST("maxwell_boltzmann_eq");
    int Nr[]={1,1,1},Nk[]={50,1,1};
    BTDistribution* f=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    double u[3]={0,0,0};
    ASSERT_TRUE(compute_maxwell_boltzmann_eq(f,1e28,300,BT_ME,u)==0,"MB fail");
    double H=compute_h_function(f);
    ASSERT_TRUE(isfinite(H),"H not finite"); bt_distribution_free(f); PASS();
}

static void test_fermi(void) {
    TEST("fermi_dirac_eq");
    int Nr[]={1,1,1},Nk[]={30,1,1};
    BTDistribution* f=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    ASSERT_TRUE(compute_fermi_dirac_eq(f,1.6e-19,300,BT_ME)==0,"FD fail");
    for(size_t i=0;i<f->grid->total_size;i++)
        ASSERT_TRUE(f->f[i]>=0&&f->f[i]<=1,"FD range");
    bt_distribution_free(f); PASS();
}

static void test_density(void) {
    TEST("particle_density");
    int Nr[]={2,1,1},Nk[]={20,1,1};
    BTDistribution* f=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    double u[3]={0,0,0};
    compute_maxwell_boltzmann_eq(f,1e28,300,BT_ME,u);
    ASSERT_TRUE(compute_particle_density(f,0,0,0)>0,"n<=0");
    bt_distribution_free(f); PASS();
}

static void test_bgk(void) {
    TEST("bgk_collision");
    int Nr[]={1,1,1},Nk[]={20,1,1};
    BTDistribution *f=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    BTDistribution *fe=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    BTDistribution *df=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    double u[3]={0,0,0};
    compute_maxwell_boltzmann_eq(fe,1e28,300,BT_ME,u);
    for(size_t i=0;i<f->grid->total_size;i++) f->f[i]=fe->f[i]*1.1;
    BTCollisionOperator coll; memset(&coll,0,sizeof(coll));
    coll.type=BT_COLLISION_BGK; coll.tau=1e-13; coll.compute=bgk_collision_compute;
    ASSERT_TRUE(bgk_collision_compute(&coll,fe,f,df)==0,"BGK fail");
    int neg=0;
    for(size_t i=0;i<df->grid->total_size;i++)
        if(f->f[i]>fe->f[i]){ ASSERT_TRUE(df->f[i]<0,"BGK sign"); neg++; }
    ASSERT_TRUE(neg>0,"no negative");
    bt_distribution_free(f); bt_distribution_free(fe); bt_distribution_free(df);
    PASS();
}

static void test_lbm_init(void) {
    TEST("d2q9_init");
    BTLattice lat; ASSERT_TRUE(d2q9_init(&lat)==0,"init fail");
    double ws=0; for(int i=0;i<9;i++) ws+=lat.w[i];
    ASSERT_FEQ(ws,1,1e-10,"weights"); bt_lattice_free(&lat); PASS();
}

static void test_lbm_eq(void) {
    TEST("lbm_equilibrium");
    BTLattice lat; d2q9_init(&lat);
    int N[3]={32,32,1}; double L[3]={1,1,1};
    BTLBMState* s=bt_lbm_alloc(&lat,N,L,0.8);
    double rho=1,u[3]={0.1,0,0},feq[9];
    lbm_compute_equilibrium(s,&rho,u,feq);
    double sum=0; for(int i=0;i<9;i++){ ASSERT_TRUE(feq[i]>0,"neg pop"); sum+=feq[i]; }
    ASSERT_FEQ(sum,rho,1e-10,"sum"); bt_lbm_free(s); PASS();
}

static void test_debye(void) {
    TEST("debye_model");
    double n=8.5e28, td=debye_temperature(5000,n);
    ASSERT_TRUE(td>10&&td<10000,"Debye range");
    double cv=phonon_heat_capacity_debye(10,td,n);
    ASSERT_TRUE(cv>0,"Cv not positive"); PASS();
}

static void test_fd_dist(void) {
    TEST("fermi_dirac_distribution");
    ASSERT_FEQ(fermi_dirac_distribution(0.5,1,0),1,1e-10,"T=0 below");
    ASSERT_FEQ(fermi_dirac_distribution(1.5,1,0),0,1e-10,"T=0 above");
    ASSERT_FEQ(fermi_dirac_distribution(1,1,300),0.5,1e-10,"f(mu)"); PASS();
}

static void test_landauer(void) {
    TEST("landauer_conductance");
    double T[]={1,0.8,0.5};
    double G0=2*BT_E*BT_E/BT_H;
    ASSERT_FEQ(landauer_conductance(T,3),G0*2.3,1e-10,"G"); PASS();
}

static void test_barrier(void) {
    TEST("transmission_barrier");
    ASSERT_TRUE(compute_transmission_barrier(10*BT_E,BT_E,1e-9,BT_ME)>0.9,"high E");
    ASSERT_TRUE(compute_transmission_barrier(0.1*BT_E,10*BT_E,1e-9,BT_ME)<0.1,"low E");
    PASS();
}

static void test_wl(void) {
    TEST("weak_localization");
    ASSERT_TRUE(weak_localization_correction(1e-10,1e-13,2)<0,"WL sign"); PASS();
}

static void test_mc(void) {
    TEST("monte_carlo");
    double L[3]={1e-6,1e-6,1e-6};
    BTMonteCarloState* mc=bt_monte_carlo_alloc(1000,L);
    ASSERT_TRUE(mc!=NULL,"alloc"); ASSERT_TRUE(mc->N_particles==1000,"N");
    double u[3]={100,0,0};
    ASSERT_TRUE(dsmc_initialize_maxwellian(mc,300,u)==0,"init");
    for(int i=0;i<mc->N_particles;i++){
        ASSERT_TRUE(isfinite(mc->v[3*i]),"non-finite v");
        ASSERT_TRUE(mc->r[3*i]>=0&&mc->r[3*i]<=L[0],"pos");
    }
    bt_monte_carlo_free(mc); PASS();
}

static void test_callaway(void) {
    TEST("callaway_model");
    BTPhononThermalConductivity r; memset(&r,0,sizeof(r));
    double n=5e28, td=debye_temperature(5000,n);
    ASSERT_TRUE(callaway_thermal_conductivity(&r,100,td,5000,1e-18,1e-18,3,0,1e-3,n)==0,"fail");
    ASSERT_TRUE(r.kappa_total>0,"kappa<=0"); PASS();
}

static void test_edge(void) {
    TEST("edge_cases");
    ASSERT_FEQ(drude_conductivity(0,1e-13,BT_ME,BT_E),0,1e-10,"zero n");
    ASSERT_FEQ(mean_free_path(1e6,1e-13),1e-7,1e-10,"mfp");
    ASSERT_FEQ(collision_rate(1e-13),1e13,1e-4,"rate");
    /* entropy test */
    int Nr[]={1,1,1},Nk[]={20,1,1};
    BTDistribution* f=bt_distribution_alloc(BT_DIM_1D,Nr,Nk);
    double u[3]={0,0,0};
    compute_maxwell_boltzmann_eq(f,1e28,300,BT_ME,u);
    double S = compute_entropy(f);
    ASSERT_TRUE(isfinite(S),"S not finite");
    /* H-function should be well-defined */
    double H = compute_h_function(f);
    ASSERT_TRUE(isfinite(H),"H not finite");
    bt_distribution_free(f); PASS();
}

int main(void) {
    printf("=== mini-boltzmann-transport Test Suite ===\n\n");
    test_alloc(); test_grid(); test_null();
    test_maxwell(); test_fermi(); test_density();
    test_drude(); test_wf(); test_hall(); test_mobility();
    test_matthiessen(); test_bloch(); test_bgk();
    test_lbm_init(); test_lbm_eq(); test_debye(); test_callaway();
    test_mc(); test_fd_dist(); test_landauer(); test_barrier();
    test_wl(); test_edge();
    printf("\n=== %d/%d tests passed ===\n",tests_passed,tests_run);
    return (tests_passed==tests_run)?0:1;
}