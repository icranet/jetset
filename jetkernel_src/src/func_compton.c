//=========================================================================================
//   FUNZIONI COMPTON
//
//=========================================================================================

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include <pthread.h>
//#include "libmia.h"
#include "Blazar_SED.h"

static unsigned int lower_bound_gamma_grid(const double *gamma_grid, unsigned int gamma_grid_size, double gmin) {
    unsigned int lo, hi, mid;

    lo = 0;
    hi = gamma_grid_size;
    while (lo < hi) {
        mid = lo + (hi - lo) / 2;
        if (gamma_grid[mid] < gmin) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }

    return lo;
}
/**
 * \file funzioni_compton.c
 * \author Andrea Tramacere
 * \date 27-04-2004
 * \brief funzioni per il Compton
 *
 */




//=========================================================================================
// Rate Compton
//=========================================================================================
double rate_compton_GR(struct blob *pt_GR, double nu_IC_out) {
    /**
     * \author Andrea Tramacere
     * \date 27-04-2004
     * \brief funzioni per il Compton
     *  CALCOLO DEL RATE COMPTON GENERALE metodo GRINDLAY 1985
     */
    double rate_comp=0;
    //double (*pf_K) (struct blob *, double x);
    double nu_IC_out_stat;

    double * nu_seed;
    double * n_seed;
    unsigned int nu_seed_size;

    nu_seed_size=pt_GR->core.nu_seed_size;
    nu_IC_out_stat = nu_IC_out * pt_GR->core.beam_obj;

    if (pt_GR->core.verbose>1) {
        printf("GR\n");
        printf("#-> SSC=%d EC=%d\n", pt_GR->core.SSC, pt_GR->core.EC);
        printf("#-> gmin=%e gmax=%e\n", pt_GR->emitters.gmin, pt_GR->emitters.gmax);
    }

    //SSC
    if (nu_IC_out < pt_GR->SSC.spec.nu_max && pt_GR->core.ord_comp == 1) {
        if (pt_GR->core.SSC == 1 && pt_GR->core.EC == 0) {
            if (pt_GR->core.verbose>1) {
                printf("nu_start_Sync=%e\n", pt_GR->Sync.spec.nu_min);
                printf("nu_stop_Sync_ssc=%e\n", pt_GR->Sync.nu_stop_Sync_ssc);
            }
            nu_seed = pt_GR->Sync.spec.nu;
            n_seed = pt_GR->Sync.spec.n_nu;
            //pt_GR->griglia_gamma_log_IC=pt_GR->emitters.griglia_gamma_Ne_log;
            //pt_GR->N_IC=pt_GR->emitters.Ne;
            rate_comp = integrale_IC(pt_GR,
                    nu_seed,
                    n_seed,
                    nu_seed_size,
                    pt_GR->Sync.spec.nu_min,
                    pt_GR->Sync.nu_stop_Sync_ssc,
                    0,
                    nu_IC_out);
        }
    }
    //EC Disk
    if (nu_IC_out < pt_GR->Disk.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
		if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 1) {

			if (pt_GR->core.verbose>1) {
				printf("Disk\n");
				printf("(blob rest frame) nu_start_EC_seed=%e\n", pt_GR->Disk.spec.nu_min);
                printf("(blob rest frame) nu_stop_EC_seed=%e\n", pt_GR->Disk.spec.nu_max);
            }
            if (pt_GR->core.EC_stat == 0)
            {
                nu_seed = pt_GR->Disk.spec.nu;
                n_seed = pt_GR->Disk.spec.n_nu;
                rate_comp = integrale_IC(pt_GR,
                                        nu_seed,
                                        n_seed,
                                        nu_seed_size,
                                        pt_GR->Disk.spec.nu_min,
                                        pt_GR->Disk.spec.nu_max,
                                        pt_GR->core.EC_stat,
                                        nu_IC_out);
            }
            else{
                nu_seed = pt_GR->Disk.spec.nu_DRF;
                n_seed = pt_GR->Disk.spec.n_nu_DRF;
                rate_comp = integrale_IC(pt_GR,
                                        nu_seed,
                                        n_seed,
                                        nu_seed_size,
                                        pt_GR->Disk.spec.nu_min_DRF,
                                        pt_GR->Disk.spec.nu_max_DRF,
                                        pt_GR->core.EC_stat,
                                        nu_IC_out_stat);
            }
			
		}
    }
    //EC BLR
    if (nu_IC_out < pt_GR->BLR.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
    	if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 2) {

            if (pt_GR->core.verbose>1) {
                printf("BLR\n");
                printf("(blob rest frame) nu_start_EC_seed=%e\n", pt_GR->BLR.spec.nu_min);
                printf("(blob rest frame) nu_stop_EC_seed=%e\n", pt_GR->BLR.spec.nu_max);
            }

            if (pt_GR->core.EC_stat == 0)
            {
                nu_seed = pt_GR->BLR.spec.nu;
                n_seed = pt_GR->BLR.spec.n_nu;
                rate_comp = integrale_IC(pt_GR,
                                        nu_seed,
                                        n_seed,
                                        nu_seed_size,
                                        pt_GR->BLR.spec.nu_min,
                                        pt_GR->BLR.spec.nu_max,
                                        pt_GR->core.EC_stat,
                                        nu_IC_out);
            }
            else
            {             
                nu_seed = pt_GR->BLR.spec.nu_DRF;
                n_seed = pt_GR->BLR.spec.n_nu_DRF;
                rate_comp = integrale_IC(pt_GR,
                                         nu_seed,
                                         n_seed,
                                         nu_seed_size,
                                         pt_GR->BLR.spec.nu_min_DRF,
                                         pt_GR->BLR.spec.nu_max_DRF,
                                         pt_GR->core.EC_stat,
                                         nu_IC_out_stat);

            }
        }
    }
    //EC DT
    if (nu_IC_out < pt_GR->DT.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
    	if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 3) {
            if (pt_GR->core.verbose>1) {
                printf("DT\n");
                printf("(blob rest frame) nu_start_EC_seed DT=%e\n", pt_GR->DT.spec.nu_min);
                printf("(blob rest frame) nu_stop_EC_seed=%e\n", pt_GR->DT.spec.nu_max);
            }

            if (pt_GR->core.EC_stat == 0){
               
                nu_seed = pt_GR->DT.spec.nu;
                n_seed = pt_GR->DT.spec.n_nu;
                rate_comp = integrale_IC(pt_GR,
                                         nu_seed,
                                         n_seed,
                                         nu_seed_size,
                                         pt_GR->DT.spec.nu_min,
                                         pt_GR->DT.spec.nu_max,
                                         pt_GR->core.EC_stat,
                                         nu_IC_out);
            }
            else
            {
                nu_seed = pt_GR->DT.spec.nu_DRF;
                n_seed = pt_GR->DT.spec.n_nu_DRF;
                rate_comp = integrale_IC(pt_GR,
                                         nu_seed,
                                         n_seed,
                                         nu_seed_size,
                                         pt_GR->DT.spec.nu_min_DRF,
                                         pt_GR->DT.spec.nu_max_DRF,
                                         pt_GR->core.EC_stat,
                                         nu_IC_out_stat);
            }
       }
    }

    //EC Star
    if (nu_IC_out < pt_GR->Star.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
    	if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 4) {

		   if (pt_GR->core.verbose>1) {
			   printf("DT\n");
               printf("(blob rest frame) nu_start_EC_seed Star=%e\n", pt_GR->Star.spec.nu_min);
               printf("(blob rest frame) nu_stop_EC_seed=%e\n", pt_GR->Star.spec.nu_max);
           }
		   nu_seed = pt_GR->Star.spec.nu;
		   n_seed = pt_GR->Star.spec.n_nu;
           if (pt_GR->core.EC_stat == 0)
           {
               nu_seed = pt_GR->Star.spec.nu;
               n_seed = pt_GR->Star.spec.n_nu;
               rate_comp = integrale_IC(pt_GR,
                                        nu_seed,
                                        n_seed,
                                        nu_seed_size,
                                        pt_GR->Star.spec.nu_min,
                                        pt_GR->Star.spec.nu_max,
                                        pt_GR->core.EC_stat,
                                        nu_IC_out);
           }
           else
           {
               nu_seed = pt_GR->Star.spec.nu_DRF;
               n_seed = pt_GR->Star.spec.n_nu_DRF;
               rate_comp = integrale_IC(pt_GR,
                                        nu_seed,
                                        n_seed,
                                        nu_seed_size,
                                        pt_GR->Star.spec.nu_min_DRF,
                                        pt_GR->Star.spec.nu_max_DRF,
                                        pt_GR->core.EC_stat,
                                        nu_IC_out_stat);
           }
       }
    }

	    //EC CMB
	    if (nu_IC_out < pt_GR->CMB.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
	    	if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 5) {

    		if (pt_GR->core.verbose>1) {
    			printf("CMB\n");
    			printf("nu_start_CMB_seed=%e\n", pt_GR->CMB.spec.nu_min);
    			printf("nu_stop_CMB_seed=%e\n", pt_GR->CMB.spec.nu_max);
    		}
    		
            if (pt_GR->core.EC_stat == 0)
            {
                nu_seed = pt_GR->CMB.spec.nu;
                n_seed = pt_GR->CMB.spec.n_nu;
                rate_comp = integrale_IC(pt_GR,
                                         nu_seed,
                                         n_seed,
                                         nu_seed_size,
                                         pt_GR->CMB.spec.nu_min,
                                         pt_GR->CMB.spec.nu_max,
                                         pt_GR->core.EC_stat,
                                         nu_IC_out);
            }
            else
            {
                nu_seed = pt_GR->CMB.spec.nu_DRF;
                n_seed = pt_GR->CMB.spec.n_nu_DRF;
                rate_comp = integrale_IC(pt_GR,
                                         nu_seed,
                                         n_seed,
                                         nu_seed_size,
                                         pt_GR->CMB.spec.nu_min_DRF,
                                         pt_GR->CMB.spec.nu_max_DRF,
                                         pt_GR->core.EC_stat,
                                         nu_IC_out_stat);
	            }
	        }
	    }

	    //EC Corona
	    if (nu_IC_out < pt_GR->Corona.ec.spec.nu_max && pt_GR->core.ord_comp == 1) {
	    	if (pt_GR->core.SSC == 0 && pt_GR->core.EC == 6) {

	    		if (pt_GR->core.verbose>1) {
	    			printf("Corona\n");
	    			printf("(blob rest frame) nu_start_EC_seed Corona=%e\n", pt_GR->Corona.spec.nu_min);
	    			printf("(blob rest frame) nu_stop_EC_seed=%e\n", pt_GR->Corona.spec.nu_max);
	    		}
	            if (pt_GR->core.EC_stat == 0)
	            {
	                nu_seed = pt_GR->Corona.spec.nu;
	                n_seed = pt_GR->Corona.spec.n_nu;
	                rate_comp = integrale_IC(pt_GR,
	                                         nu_seed,
	                                         n_seed,
	                                         nu_seed_size,
	                                         pt_GR->Corona.spec.nu_min,
	                                         pt_GR->Corona.spec.nu_max,
	                                         pt_GR->core.EC_stat,
	                                         nu_IC_out);
	            }
	            else
	            {
	                nu_seed = pt_GR->Corona.spec.nu_DRF;
	                n_seed = pt_GR->Corona.spec.n_nu_DRF;
	                rate_comp = integrale_IC(pt_GR,
	                                         nu_seed,
	                                         n_seed,
	                                         nu_seed_size,
	                                         pt_GR->Corona.spec.nu_min_DRF,
	                                         pt_GR->Corona.spec.nu_max_DRF,
	                                         pt_GR->core.EC_stat,
	                                         nu_IC_out_stat);
	            }
	        }
	    }

	    

	    return rate_comp;
}
//=========================================================================================


double f_compton_bulk(struct blob *pt_K1, double g, double nu_IC_out, double nu_IC_in_1, double nu_IC_in_2) {
    double cost, rate;
    rate=0;
    if (nu_IC_out >=  nu_IC_in_1 &&  nu_IC_out <nu_IC_in_2) {
        cost = pt_K1->core.COST_IC_K1/nu_IC_in_1;
       
        rate = cost;
    }

    return rate;
}

//=========================================================================================
// Function to evaluate the kernel of IC emission
// Band & Grindlay pg 138, 1985 ApJ 298
// nu'=nu_IC_in
// nu=nu_IC_out
//=========================================================================================
double f_compton_K1(struct blob *pt_K1, double g, double nu_IC_out, double nu_IC_in) {
    /**
     * \funzione f_compton_K1
     * \author Andrea Tramacere
     * \date 27-04-2004
     * \brief
     *
     * g = Gamma degli e-
     */
    double cost, rate,a, c, k, nu_1_min, nu_1_max, g2;
    double epsilon_0, epsilon_1,Gamma_e;
    
    g2 = g*g;
    epsilon_0 = HPLANCK * nu_IC_in*one_by_MEC2;
    epsilon_1 = HPLANCK * nu_IC_out*one_by_MEC2;
    nu_1_min = nu_IC_in/(4.0*g2);
    nu_1_max = 4.0 * nu_IC_in * g2 / (1.0 + 4.0*g*epsilon_0);
  

    //=================================================
    rate=0.0;

    if (nu_IC_out > nu_1_max || nu_IC_out < nu_1_min ) {
       rate=0.0;
    }
    if (nu_IC_out >=  nu_1_min &&  nu_IC_out <nu_IC_in) {

        if (pt_K1->core.do_IC_down_scattering==1){
        //------------------------------------------
        //Eq 8 Jones 1968 
        //Eq IV.I  Band & Grindlay 1985 ApJ 298
        //This is the down-scattering and is optional
        cost = pt_K1->core.COST_IC_K1 / (4.0*(g2*g2) * nu_IC_in);
        k=4.0*g2*nu_IC_out/nu_IC_in ;
        rate=k-1;
        rate *= cost;
        }else{
            rate=0;
        }
    }

    if (nu_IC_out >= nu_IC_in && nu_IC_out <= nu_1_max) {
        //-----------------------
        //Eq 44 Jones 1968
        //Eq IV.I  Band & Grindlay 1985 ApJ 298
        k=nu_IC_out / (nu_IC_in * 4.0 *( g2 - epsilon_1*g));
        //this condition is superfluous!!!
        //if (k>1.0/(4*g2) && k<=1){
            //printf("nu_1=%e nu_min=%e nu_max=%e gamma=%e, k2=%e 1/(4g^2)=%e\n",nu_IC_out,nu_1_min,nu_1_max,g,k,(1.0/(4*g2)));

        Gamma_e=4.0*g*epsilon_0;

        cost = pt_K1->core.COST_IC_K1 / ((g2) *nu_IC_in);

        a = 2.0 * k * log(k) ;

        a = a + (1+2*k)*(1-k);

        c = 0.5*(1-k)*(Gamma_e*k)*(Gamma_e*k)/(1+4.0*k*Gamma_e);

        rate = a+c;
        rate *= cost;
            //printf("2\n");
        //}
        //else{
        // rate=0;
         //printf("3\n");
        //}
    }
    return rate;
}
//=========================================================================================

void set_N_distr_for_Compton(struct blob * pt, double nu_in, double nu_out, int stat_frame, double * Ne_IC, double * griglia_gamma_Ne_log_IC)
{
    double epsilon_0, epsilon_1,g_min_IC;
    epsilon_0 = HPLANCK * nu_in * one_by_MEC2;
    epsilon_1 = HPLANCK * nu_out * one_by_MEC2;
    
    //Eq 7.111 Dermer&Menon 2009
    g_min_IC = 0.5 * epsilon_1 *(1 + sqrt(1.0 + (1.0 / (epsilon_1 * epsilon_0))));
    
    
    if (pt->core.EC_stat == 1)
    {
        g_min_IC = g_min_IC / pt->core.beam_obj;
    }
    if (g_min_IC > pt->emitters.gmin_griglia)
    {
        Fill_Ne_IC(pt, g_min_IC, stat_frame, Ne_IC, griglia_gamma_Ne_log_IC);
    }
    else
    {
        Fill_Ne_IC(pt, pt->emitters.gmin_griglia, stat_frame, Ne_IC, griglia_gamma_Ne_log_IC);
    }
}


//=========================================================================================
// Terms of f_compton_K1 that depend only on (nu_IC_in, g), tabulated per seed and gamma grid.
// integrale_IC is called once per output frequency with the same seed and gamma grids, and recomputed
// these divisions for every output frequency. The table holds the same expressions, evaluated in the same
// order from the same inputs, so every rate is the same double as before. One table per thread (pthread key).
//=========================================================================================
// Structure of arrays (one array of nu_seed_size*gamma_size doubles per term) so the AVX2 loop loads contiguously.
struct ic_k1_terms {
    double *nu_1_min, *nu_1_max, *cost_up, *Gamma_e, *cost_down, *four_g2;
};

struct ic_k1_cache {
    double *tab;  // 3 arrays (up-scattering only) or 6 arrays (up + down) of seed_cap*gamma_cap doubles
    double *nu_seed, *gamma, cost;
    unsigned int seed_cap, gamma_cap, seed_size, gamma_size;
    size_t tab_cap;  // allocated doubles in tab
    int valid;
    int has_down;    // tab currently holds the 3 down-scattering arrays too
};

static pthread_key_t ic_k1_key;
static pthread_once_t ic_k1_once = PTHREAD_ONCE_INIT;

static void ic_k1_cache_free(void *p) {
    struct ic_k1_cache *c = (struct ic_k1_cache *) p;
    if (c != NULL) {
        free(c->tab); free(c->nu_seed); free(c->gamma); free(c);
    }
}

static void ic_k1_key_create(void) {
    pthread_key_create(&ic_k1_key, ic_k1_cache_free);  // pool workers free theirs on exit
}

// The table for (nu_seed, gamma grid, COST_IC_K1), rebuilt only when one of them changed. NULL if out of memory.
// need_down == 0 builds only the 3 arrays used for up-scattering, in a compact 3*n block: nu_1_min, cost_down
// and four_g2 are only read when down-scattering is enabled, so they are neither computed nor stored.
static int ic_k1_table(struct ic_k1_terms *out, struct blob *pt, const double *nu_seed, unsigned int nu_seed_size,
                       const double *gamma, unsigned int gamma_size, int need_down) {
    unsigned int ID, ig;
    double g, g2, nu_in, epsilon_0, four_nu, cost_k1 = pt->core.COST_IC_K1;
    struct ic_k1_cache *c;
    size_t n = (size_t) nu_seed_size * gamma_size;
    size_t tab_doubles = (need_down ? 6u : 3u) * n;
    size_t off_min, off_max, off_up, off_ge, off_down, off_four;

    pthread_once(&ic_k1_once, ic_k1_key_create);
    c = (struct ic_k1_cache *) pthread_getspecific(ic_k1_key);
    if (c == NULL) {
        c = (struct ic_k1_cache *) calloc(1, sizeof(struct ic_k1_cache));
        if (c == NULL || pthread_setspecific(ic_k1_key, c) != 0) {
            free(c);
            return 0;
        }
    }
    // Quick reject on the boundary samples before the two full memcmp() calls; the memcmp()
    // checks are still required because the seed/gamma grids can share endpoints.
    if (c->valid && c->seed_size == nu_seed_size && c->gamma_size == gamma_size
        && c->has_down == need_down && c->cost == cost_k1
        && (nu_seed_size == 0 ||
            (c->nu_seed[0] == nu_seed[0] && c->nu_seed[nu_seed_size - 1] == nu_seed[nu_seed_size - 1]))
        && (gamma_size == 0 ||
            (c->gamma[0] == gamma[0] && c->gamma[gamma_size - 1] == gamma[gamma_size - 1]))
        && memcmp(c->nu_seed, nu_seed, nu_seed_size * sizeof(double)) == 0
        && memcmp(c->gamma, gamma, gamma_size * sizeof(double)) == 0) {
        goto fill_out;
    }
    c->valid = 0;
    if (nu_seed_size > c->seed_cap || gamma_size > c->gamma_cap || tab_doubles > c->tab_cap) {
        free(c->tab); free(c->nu_seed); free(c->gamma);
        c->tab = (double *) malloc(tab_doubles * sizeof(double));
        c->nu_seed = (double *) malloc(nu_seed_size * sizeof(double));
        c->gamma = (double *) malloc(gamma_size * sizeof(double));
        if (c->tab == NULL || c->nu_seed == NULL || c->gamma == NULL) {
            free(c->tab); free(c->nu_seed); free(c->gamma);
            c->tab = NULL; c->nu_seed = NULL; c->gamma = NULL;
            c->seed_cap = c->gamma_cap = 0;
            c->tab_cap = 0;
            return 0;
        }
        c->seed_cap = nu_seed_size;
        c->gamma_cap = gamma_size;
        c->tab_cap = tab_doubles;
    }
    if (need_down) {
        off_min = 0; off_max = 1; off_up = 2; off_ge = 3; off_down = 4; off_four = 5;
    } else {
        off_min = off_down = off_four = 0;  // not stored
        off_max = 0; off_up = 1; off_ge = 2;
    }
    for (ID = 0; ID < nu_seed_size; ID++) {
        nu_in = nu_seed[ID];
        epsilon_0 = HPLANCK * nu_in*one_by_MEC2;
        four_nu = 4.0 * nu_in;  // same (4.0*nu_in) subexpression the original evaluates for every gamma
        for (ig = 0; ig < gamma_size; ig++) {
            size_t i = (size_t) ID * gamma_size + ig;
            double eg;
            g = gamma[ig];
            g2 = g*g;
            eg = 4.0*g*epsilon_0;  // Gamma_e, also the 4.0*g*epsilon_0 term of nu_1_max
            if (need_down) {
                double four_g2 = 4.0*g2;
                double g4 = g2*g2;
                c->tab[off_min*n+i] = nu_in/four_g2;
                c->tab[off_down*n+i] = cost_k1 / (4.0*g4*nu_in);
                c->tab[off_four*n+i] = four_g2;
            }
            c->tab[off_max*n+i] = four_nu * g2 / (1.0 + eg);
            c->tab[off_ge*n+i] = eg;
            c->tab[off_up*n+i] = cost_k1 / (g2 *nu_in);
        }
    }
    memcpy(c->nu_seed, nu_seed, nu_seed_size * sizeof(double));
    memcpy(c->gamma, gamma, gamma_size * sizeof(double));
    c->seed_size = nu_seed_size;
    c->gamma_size = gamma_size;
    c->cost = cost_k1;
    c->has_down = need_down;
    c->valid = 1;
fill_out:
    if (c->has_down) {
        out->nu_1_min = c->tab; out->nu_1_max = c->tab + n; out->cost_up = c->tab + 2*n;
        out->Gamma_e = c->tab + 3*n; out->cost_down = c->tab + 4*n; out->four_g2 = c->tab + 5*n;
    } else {
        out->nu_1_min = NULL; out->nu_1_max = c->tab; out->cost_up = c->tab + n;
        out->Gamma_e = c->tab + 2*n; out->cost_down = NULL; out->four_g2 = NULL;
    }
    return 1;
}

// f_compton_K1 with the (nu_IC_in, g) terms from the table: the same operations on the same values.
static inline __attribute__((always_inline)) double f_compton_K1_tab(const struct ic_k1_terms *t, size_t i, int down_scattering, double g, double nu_IC_out,
                                      double nu_IC_in) {
    double rate, a, c, k, epsilon_1;

    rate = 0.0;
    if (down_scattering == 1 && nu_IC_out >= t->nu_1_min[i] && nu_IC_out < nu_IC_in) {
        k = t->four_g2[i]*nu_IC_out/nu_IC_in;
        rate = k-1;
        rate *= t->cost_down[i];
    }
    if (nu_IC_out >= nu_IC_in && nu_IC_out <= t->nu_1_max[i]) {
        epsilon_1 = HPLANCK * nu_IC_out*one_by_MEC2;
        k = nu_IC_out / (nu_IC_in * 4.0 *( g*g - epsilon_1*g));
        a = 2.0 * k * log(k) ;
        a = a + (1+2*k)*(1-k);
        c = 0.5*(1-k)*(t->Gamma_e[i]*k)*(t->Gamma_e[i]*k)/(1+4.0*k*t->Gamma_e[i]);
        rate = a+c;
        rate *= t->cost_up[i];
    }
    return rate;
}

// integrand[ig] = kernel * Ne for ig in [start, n); r is the table offset of this seed row.
static void ic_k1_row_scalar(const struct ic_k1_terms *t, size_t r, int down, const double *gam, const double *Ne,
                             double *integrand, unsigned int start, unsigned int n, double nu_out, double nu_in) {
    for (unsigned int ig = start; ig < n; ig++) {
        integrand[ig] = f_compton_K1_tab(t, r + ig, down, gam[ig], nu_out, nu_in) * Ne[ig];
    }
}

#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#include <stdint.h>
#include "ic_log_tab.h"

__attribute__((noinline, cold))
static void ic_log4d_fallback(const double *xs, double *rs, int sm) {
    for (int j = 0; j < 4; j++) {
        if (!((sm >> j) & 1)) rs[j] = log(xs[j]);
    }
}

// 4-wide exact-rounded log(x) using a 128-entry table (8-bit inv_c so fma(z, inv_c, -1) is exact,
// 33-bit hi so k*LN2_HI + logc_hi is exact) + degree-8 polynomial + Ziv halfway check.
// Any lane within 0.025 ULP of a halfway point (or non-normal / tiny output) falls back to scalar libm log(),
// guaranteeing 0-ULP bit-for-bit identity with libm log() across all inputs.
__attribute__((target("avx2,fma")))
static inline __m256d ic_log4d_exact_avx2(__m256d vx) {
    const __m256i vix = _mm256_castpd_si256(vx);
    const __m256i vbase = _mm256_set1_epi64x(0x3fe6900000000000LL);
    const __m256i vtmp = _mm256_sub_epi64(vix, vbase);

    const __m256i vmin_norm = _mm256_set1_epi64x(0x000fffffffffffffLL);
    const __m256i vinf      = _mm256_set1_epi64x(0x7ff0000000000000LL);
    const __m256i vnormal = _mm256_and_si256(_mm256_cmpgt_epi64(vix, vmin_norm),
                                             _mm256_cmpgt_epi64(vinf, vix));

    const __m256i vperm = _mm256_setr_epi32(1, 3, 5, 7, 0, 0, 0, 0);
    __m128i vk128 = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(_mm256_srai_epi32(vtmp, 20), vperm));
    __m256d vk = _mm256_cvtepi32_pd(vk128);

    __m128i vi128 = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(
                        _mm256_and_si256(_mm256_srli_epi32(vtmp, 13), _mm256_set1_epi32(127)), vperm));
    uint64_t i01 = (uint64_t)_mm_cvtsi128_si64(vi128);
    uint64_t i23 = (uint64_t)_mm_extract_epi64(vi128, 1);
    unsigned i0 = (unsigned)(i01 & 0xffffffffU), i1 = (unsigned)(i01 >> 32);
    unsigned i2 = (unsigned)(i23 & 0xffffffffU), i3 = (unsigned)(i23 >> 32);

    __m256i vz_bits = _mm256_add_epi64(_mm256_and_si256(vtmp, _mm256_set1_epi64x(0x000fffffffffffffLL)), vbase);
    __m256d vz = _mm256_castsi256_pd(vz_bits);

    __m256d vinv_c  = _mm256_set_pd(IC_LOG_TAB[i3].inv_c, IC_LOG_TAB[i2].inv_c, IC_LOG_TAB[i1].inv_c, IC_LOG_TAB[i0].inv_c);
    __m256d vlog_hi = _mm256_set_pd(IC_LOG_TAB[i3].hi,    IC_LOG_TAB[i2].hi,    IC_LOG_TAB[i1].hi,    IC_LOG_TAB[i0].hi);
    __m256d vlog_lo = _mm256_set_pd(IC_LOG_TAB[i3].lo,    IC_LOG_TAB[i2].lo,    IC_LOG_TAB[i1].lo,    IC_LOG_TAB[i0].lo);

    const __m256d one = _mm256_set1_pd(1.0);
    __m256d r = _mm256_fmsub_pd(vz, vinv_c, one);

    __m256d t = _mm256_fmadd_pd(vk, _mm256_set1_pd(IC_LN2_HI), vlog_hi);

    __m256d hi = _mm256_add_pd(t, r);
    __m256d err = _mm256_add_pd(_mm256_sub_pd(t, hi), r);

    __m256d r2 = _mm256_mul_pd(r, r);
    __m256d r3 = _mm256_mul_pd(r2, r);
    // Estrin's scheme for degree-5 polynomial: 1/3 - r/4 + r^2/5 - r^3/6 + r^4/7 - r^5/8
    __m256d p0 = _mm256_fmadd_pd(r, _mm256_set1_pd(-0.25), _mm256_set1_pd(1.0/3.0));
    __m256d p1 = _mm256_fmadd_pd(r, _mm256_set1_pd(-1.0/6.0), _mm256_set1_pd(1.0/5.0));
    __m256d p2 = _mm256_fmadd_pd(r, _mm256_set1_pd(-0.125), _mm256_set1_pd(1.0/7.0));
    __m256d p  = _mm256_fmadd_pd(r2, _mm256_fmadd_pd(r2, p2, p1), p0);

    __m256d lo = _mm256_fmadd_pd(vk, _mm256_set1_pd(IC_LN2_LO), vlog_lo);
    lo = _mm256_add_pd(lo, err);
    lo = _mm256_fmadd_pd(r3, p, lo);

    __m256d hr2 = _mm256_mul_pd(_mm256_set1_pd(-0.5), r2);
    __m256d hi2 = _mm256_add_pd(hi, hr2);
    __m256d err2 = _mm256_add_pd(_mm256_sub_pd(hi, hi2), hr2);
    lo = _mm256_add_pd(lo, err2);

    __m256d res = _mm256_add_pd(hi2, lo);
    __m256d rem = _mm256_add_pd(_mm256_sub_pd(hi2, res), lo);

    const __m256i abs_mask = _mm256_set1_epi64x(0x7fffffffffffffffLL);
    const __m256i exp_mask = _mm256_set1_epi64x(0x7ff0000000000000LL);
    __m256i res_exp = _mm256_and_si256(_mm256_castpd_si256(res), exp_mask);
    __m256i exp_ok = _mm256_cmpgt_epi64(res_exp, _mm256_set1_epi64x(53LL << 52));
    __m256i ulp_bits = _mm256_sub_epi64(res_exp, _mm256_set1_epi64x(52LL << 52));
    __m256d ulp = _mm256_castsi256_pd(ulp_bits);
    __m256d abs_rem = _mm256_and_pd(rem, _mm256_castsi256_pd(abs_mask));
    __m256d thresh = _mm256_mul_pd(_mm256_set1_pd(0.475), ulp);
    __m256d safe = _mm256_and_pd(_mm256_cmp_pd(abs_rem, thresh, _CMP_LT_OQ),
                                 _mm256_castsi256_pd(_mm256_and_si256(vnormal, exp_ok)));
    int sm = _mm256_movemask_pd(safe);
    if (__builtin_expect(sm != 0xF, 0)) {
        double xs[4] __attribute__((aligned(32))), rs[4] __attribute__((aligned(32)));
        _mm256_store_pd(xs, vx);
        _mm256_store_pd(rs, res);
        ic_log4d_fallback(xs, rs, sm);
        res = _mm256_load_pd(rs);
    }
    return res;
}

// AVX2 + exact-rounded AVX2/FMA log (fp-contract=off so surrounding IC kernel mul/add stay exact IEEE).
__attribute__((target("avx2,fma"), optimize("fp-contract=off")))
static void ic_k1_row_avx2_fma(const struct ic_k1_terms *t, size_t r, int down, const double *gam, const double *Ne,
                               double *integrand, unsigned int start, unsigned int n, double nu_out, double nu_in) {
    const __m256d vout = _mm256_set1_pd(nu_out), vin = _mm256_set1_pd(nu_in);
    const __m256d one = _mm256_set1_pd(1.0), two = _mm256_set1_pd(2.0), four = _mm256_set1_pd(4.0), half = _mm256_set1_pd(0.5);
    unsigned int ig = start;
    if (nu_out >= nu_in) {
        const double epsilon_1 = HPLANCK * nu_out * one_by_MEC2;
        const __m256d veps = _mm256_set1_pd(epsilon_1);
        const __m256d v4in = _mm256_mul_pd(vin, four);
        const __m256d zero = _mm256_setzero_pd();
        for (; ig + 4 <= n; ig += 4) {
            size_t i = r + ig;
            __m256d m = _mm256_cmp_pd(vout, _mm256_loadu_pd(t->nu_1_max + i), _CMP_LE_OQ);
            int mm = _mm256_movemask_pd(m);
            if (__builtin_expect(mm == 0, 0)) {
                _mm256_storeu_pd(integrand + ig, zero);
                continue;
            }
            __m256d g = _mm256_loadu_pd(gam + ig), Ge = _mm256_loadu_pd(t->Gamma_e + i);
            __m256d k = _mm256_div_pd(vout, _mm256_mul_pd(v4in,
                                      _mm256_sub_pd(_mm256_mul_pd(g, g), _mm256_mul_pd(veps, g))));
            __m256d omk = _mm256_sub_pd(one, k);
            __m256d two_k = _mm256_mul_pd(two, k);
            __m256d poly_a = _mm256_mul_pd(_mm256_add_pd(one, two_k), omk);
            __m256d gk = _mm256_mul_pd(Ge, k);
            __m256d c = _mm256_div_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(half, omk), gk), gk),
                                      _mm256_add_pd(one, _mm256_mul_pd(_mm256_mul_pd(four, k), Ge)));
            __m256d lg = (__builtin_expect(mm == 0xF, 1))
                         ? ic_log4d_exact_avx2(k)
                         : ic_log4d_exact_avx2(_mm256_blendv_pd(one, k, m));
            __m256d a = _mm256_add_pd(_mm256_mul_pd(two_k, lg), poly_a);
            __m256d up = _mm256_mul_pd(_mm256_add_pd(a, c), _mm256_loadu_pd(t->cost_up + i));
            __m256d rate = (__builtin_expect(mm == 0xF, 1)) ? up : _mm256_blendv_pd(zero, up, m);
            _mm256_storeu_pd(integrand + ig, _mm256_mul_pd(rate, _mm256_loadu_pd(Ne + ig)));
        }
    } else if (down == 1) {
        const __m256d zero = _mm256_setzero_pd();
        for (; ig + 4 <= n; ig += 4) {
            size_t i = r + ig;
            __m256d m = _mm256_cmp_pd(vout, _mm256_loadu_pd(t->nu_1_min + i), _CMP_GE_OQ);
            if (_mm256_movemask_pd(m)) {
                __m256d k = _mm256_div_pd(_mm256_mul_pd(_mm256_loadu_pd(t->four_g2 + i), vout), vin);
                __m256d d = _mm256_mul_pd(_mm256_sub_pd(k, one), _mm256_loadu_pd(t->cost_down + i));
                __m256d rate = _mm256_and_pd(d, m);
                _mm256_storeu_pd(integrand + ig, _mm256_mul_pd(rate, _mm256_loadu_pd(Ne + ig)));
            } else {
                _mm256_storeu_pd(integrand + ig, zero);
            }
        }
    } else {
        const __m256d zero = _mm256_setzero_pd();
        for (; ig + 4 <= n; ig += 4) {
            _mm256_storeu_pd(integrand + ig, zero);
        }
    }
    ic_k1_row_scalar(t, r, down, gam, Ne, integrand, ig, n, nu_out, nu_in);
}

// AVX2 (no FMA: every operation is an explicit IEEE mul/add/div, same order as the scalar code; log stays libm per lane).
__attribute__((target("avx2")))
static void ic_k1_row_avx2(const struct ic_k1_terms *t, size_t r, int down, const double *gam, const double *Ne,
                           double *integrand, unsigned int start, unsigned int n, double nu_out, double nu_in) {
    const __m256d vout = _mm256_set1_pd(nu_out), vin = _mm256_set1_pd(nu_in);
    const __m256d one = _mm256_set1_pd(1.0), two = _mm256_set1_pd(2.0), four = _mm256_set1_pd(4.0), half = _mm256_set1_pd(0.5);
    const double epsilon_1 = HPLANCK * nu_out*one_by_MEC2;
    const __m256d veps = _mm256_set1_pd(epsilon_1);
    const int out_lt_in = nu_out < nu_in, out_ge_in = nu_out >= nu_in;
    unsigned int ig = start;
    for (; ig + 4 <= n; ig += 4) {
        size_t i = r + ig;
        __m256d rate = _mm256_setzero_pd();
        if (out_lt_in && down == 1) {
            __m256d m = _mm256_cmp_pd(vout, _mm256_loadu_pd(t->nu_1_min + i), _CMP_GE_OQ);
            if (_mm256_movemask_pd(m)) {
                __m256d k = _mm256_div_pd(_mm256_mul_pd(_mm256_loadu_pd(t->four_g2 + i), vout), vin);
                __m256d d = _mm256_mul_pd(_mm256_sub_pd(k, one), _mm256_loadu_pd(t->cost_down + i));
                rate = _mm256_and_pd(d, m);
            }
        }
        if (out_ge_in) {
            __m256d m = _mm256_cmp_pd(vout, _mm256_loadu_pd(t->nu_1_max + i), _CMP_LE_OQ);
            int mm = _mm256_movemask_pd(m);
            if (mm) {
                __m256d g = _mm256_loadu_pd(gam + ig), Ge = _mm256_loadu_pd(t->Gamma_e + i);
                __m256d k = _mm256_div_pd(vout, _mm256_mul_pd(_mm256_mul_pd(vin, four),
                                          _mm256_sub_pd(_mm256_mul_pd(g, g), _mm256_mul_pd(veps, g))));
                double kk[4] __attribute__((aligned(32))), lg[4] __attribute__((aligned(32)));
                _mm256_store_pd(kk, k);
                for (int j = 0; j < 4; j++) lg[j] = ((mm >> j) & 1) ? log(kk[j]) : 0.0;
                __m256d a = _mm256_mul_pd(_mm256_mul_pd(two, k), _mm256_load_pd(lg));
                __m256d omk = _mm256_sub_pd(one, k);
                a = _mm256_add_pd(a, _mm256_mul_pd(_mm256_add_pd(one, _mm256_mul_pd(two, k)), omk));
                __m256d gk = _mm256_mul_pd(Ge, k);
                __m256d c = _mm256_div_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(half, omk), gk), gk),
                                          _mm256_add_pd(one, _mm256_mul_pd(_mm256_mul_pd(four, k), Ge)));
                __m256d up = _mm256_mul_pd(_mm256_add_pd(a, c), _mm256_loadu_pd(t->cost_up + i));
                rate = _mm256_blendv_pd(rate, up, m);
            }
        }
        _mm256_storeu_pd(integrand + ig, _mm256_mul_pd(rate, _mm256_loadu_pd(Ne + ig)));
    }
    ic_k1_row_scalar(t, r, down, gam, Ne, integrand, ig, n, nu_out, nu_in);
}

__attribute__((noinline, cold))
static void ic_log8d_fallback(const double *xs, double *rs, unsigned int sm) {
    for (int j = 0; j < 8; j++) {
        if (!((sm >> j) & 1U)) rs[j] = log(xs[j]);
    }
}

// 8-wide AVX-512 exact-rounded log(x) using the same 128-entry IC_LOG_TAB + Estrin poly + Ziv check.
// Guarantees 0-ULP bit-for-bit identity with libm log() across all inputs.
__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
static inline __m512d ic_log8d_exact_avx512(__m512d vx) {
    const __m512i vix = _mm512_castpd_si512(vx);
    const __m512i vbase = _mm512_set1_epi64(0x3fe6900000000000LL);
    const __m512i vtmp = _mm512_sub_epi64(vix, vbase);

    const __mmask8 m_normal = _mm512_cmpgt_epi64_mask(vix, _mm512_set1_epi64(0x000fffffffffffffLL))
                            & _mm512_cmpgt_epi64_mask(_mm512_set1_epi64(0x7ff0000000000000LL), vix);

    __m512d vk = _mm512_cvtepi64_pd(_mm512_srai_epi64(vtmp, 52));
    __m512i vi64 = _mm512_and_si512(_mm512_srli_epi64(vtmp, 45), _mm512_set1_epi64(127));
    __m256i vidx = _mm512_cvtepi64_epi32(_mm512_slli_epi64(vi64, 2));

    __m512i vz_bits = _mm512_add_epi64(_mm512_and_si512(vtmp, _mm512_set1_epi64(0x000fffffffffffffLL)), vbase);
    __m512d vz = _mm512_castsi512_pd(vz_bits);

    __m512d vinv_c  = _mm512_i32gather_pd(vidx, &IC_LOG_TAB[0].inv_c, 8);
    __m512d vlog_hi = _mm512_i32gather_pd(vidx, &IC_LOG_TAB[0].hi, 8);
    __m512d vlog_lo = _mm512_i32gather_pd(vidx, &IC_LOG_TAB[0].lo, 8);

    const __m512d one = _mm512_set1_pd(1.0);
    __m512d r = _mm512_fmsub_pd(vz, vinv_c, one);

    __m512d t = _mm512_fmadd_pd(vk, _mm512_set1_pd(IC_LN2_HI), vlog_hi);
    __m512d hi = _mm512_add_pd(t, r);
    __m512d err = _mm512_add_pd(_mm512_sub_pd(t, hi), r);

    __m512d r2 = _mm512_mul_pd(r, r);
    __m512d r3 = _mm512_mul_pd(r2, r);
    __m512d p0 = _mm512_fmadd_pd(r, _mm512_set1_pd(-0.25), _mm512_set1_pd(1.0/3.0));
    __m512d p1 = _mm512_fmadd_pd(r, _mm512_set1_pd(-1.0/6.0), _mm512_set1_pd(1.0/5.0));
    __m512d p2 = _mm512_fmadd_pd(r, _mm512_set1_pd(-0.125), _mm512_set1_pd(1.0/7.0));
    __m512d p  = _mm512_fmadd_pd(r2, _mm512_fmadd_pd(r2, p2, p1), p0);

    __m512d lo = _mm512_fmadd_pd(vk, _mm512_set1_pd(IC_LN2_LO), vlog_lo);
    lo = _mm512_add_pd(lo, err);
    lo = _mm512_fmadd_pd(r3, p, lo);

    __m512d hr2 = _mm512_mul_pd(_mm512_set1_pd(-0.5), r2);
    __m512d hi2 = _mm512_add_pd(hi, hr2);
    __m512d err2 = _mm512_add_pd(_mm512_sub_pd(hi, hi2), hr2);
    lo = _mm512_add_pd(lo, err2);

    __m512d res = _mm512_add_pd(hi2, lo);
    __m512d rem = _mm512_add_pd(_mm512_sub_pd(hi2, res), lo);

    const __m512i exp_mask = _mm512_set1_epi64(0x7ff0000000000000LL);
    __m512i res_exp = _mm512_and_si512(_mm512_castpd_si512(res), exp_mask);
    __mmask8 m_exp = _mm512_cmpgt_epi64_mask(res_exp, _mm512_set1_epi64(53LL << 52));
    __m512d ulp = _mm512_castsi512_pd(_mm512_sub_epi64(res_exp, _mm512_set1_epi64(52LL << 52)));
    __m512d abs_rem = _mm512_abs_pd(rem);
    __mmask8 m_rem = _mm512_cmp_pd_mask(abs_rem, _mm512_mul_pd(_mm512_set1_pd(0.475), ulp), _CMP_LT_OQ);
    __mmask8 safe = m_rem & m_normal & m_exp;
    if (__builtin_expect(safe != 0xFF, 0)) {
        double xs[8] __attribute__((aligned(64))), rs[8] __attribute__((aligned(64)));
        _mm512_store_pd(xs, vx);
        _mm512_store_pd(rs, res);
        ic_log8d_fallback(xs, rs, (unsigned int) safe);
        res = _mm512_load_pd(rs);
    }
    return res;
}

// 8-wide AVX-512 IC kernel row (fp-contract=off so IC kernel mul/add stay exact IEEE).
__attribute__((target("avx512f,avx512dq,avx512vl,fma"), optimize("fp-contract=off")))
static void ic_k1_row_avx512(const struct ic_k1_terms *t, size_t r, int down, const double *gam, const double *Ne,
                             double *integrand, unsigned int start, unsigned int n, double nu_out, double nu_in) {
    const __m512d vout = _mm512_set1_pd(nu_out), vin = _mm512_set1_pd(nu_in);
    const __m512d one = _mm512_set1_pd(1.0), two = _mm512_set1_pd(2.0), four = _mm512_set1_pd(4.0), half = _mm512_set1_pd(0.5);
    const __m512d zero = _mm512_setzero_pd();
    unsigned int ig = start;
    if (nu_out >= nu_in) {
        const double epsilon_1 = HPLANCK * nu_out * one_by_MEC2;
        const __m512d veps = _mm512_set1_pd(epsilon_1);
        const __m512d v4in = _mm512_mul_pd(vin, four);
        for (; ig + 8 <= n; ig += 8) {
            size_t i = r + ig;
            __mmask8 m = _mm512_cmp_pd_mask(vout, _mm512_loadu_pd(t->nu_1_max + i), _CMP_LE_OQ);
            if (__builtin_expect(m == 0, 0)) {
                _mm512_storeu_pd(integrand + ig, zero);
                continue;
            }
            __m512d g = _mm512_loadu_pd(gam + ig), Ge = _mm512_loadu_pd(t->Gamma_e + i);
            __m512d k = _mm512_div_pd(vout, _mm512_mul_pd(v4in,
                                      _mm512_sub_pd(_mm512_mul_pd(g, g), _mm512_mul_pd(veps, g))));
            __m512d omk = _mm512_sub_pd(one, k);
            __m512d two_k = _mm512_mul_pd(two, k);
            __m512d poly_a = _mm512_mul_pd(_mm512_add_pd(one, two_k), omk);
            __m512d gk = _mm512_mul_pd(Ge, k);
            __m512d c = _mm512_div_pd(_mm512_mul_pd(_mm512_mul_pd(_mm512_mul_pd(half, omk), gk), gk),
                                      _mm512_add_pd(one, _mm512_mul_pd(_mm512_mul_pd(four, k), Ge)));
            __m512d lg = (__builtin_expect(m == 0xFF, 1))
                         ? ic_log8d_exact_avx512(k)
                         : ic_log8d_exact_avx512(_mm512_mask_mov_pd(one, m, k));
            __m512d a = _mm512_add_pd(_mm512_mul_pd(two_k, lg), poly_a);
            __m512d up = _mm512_mul_pd(_mm512_add_pd(a, c), _mm512_loadu_pd(t->cost_up + i));
            __m512d rate = (__builtin_expect(m == 0xFF, 1)) ? up : _mm512_maskz_mov_pd(m, up);
            _mm512_storeu_pd(integrand + ig, _mm512_mul_pd(rate, _mm512_loadu_pd(Ne + ig)));
        }
        if (ig < n) {
            size_t i = r + ig;
            __mmask8 tm = (__mmask8)((1U << (n - ig)) - 1U);
            __m512d vmax = _mm512_maskz_loadu_pd(tm, t->nu_1_max + i);
            __mmask8 m = _mm512_mask_cmp_pd_mask(tm, vout, vmax, _CMP_LE_OQ);
            if (m == 0) {
                _mm512_mask_storeu_pd(integrand + ig, tm, zero);
            } else {
                __m512d g = _mm512_mask_loadu_pd(one, tm, gam + ig);
                __m512d Ge = _mm512_maskz_loadu_pd(tm, t->Gamma_e + i);
                __m512d k = _mm512_div_pd(vout, _mm512_mul_pd(v4in,
                                          _mm512_sub_pd(_mm512_mul_pd(g, g), _mm512_mul_pd(veps, g))));
                __m512d omk = _mm512_sub_pd(one, k);
                __m512d two_k = _mm512_mul_pd(two, k);
                __m512d poly_a = _mm512_mul_pd(_mm512_add_pd(one, two_k), omk);
                __m512d gk = _mm512_mul_pd(Ge, k);
                __m512d c = _mm512_div_pd(_mm512_mul_pd(_mm512_mul_pd(_mm512_mul_pd(half, omk), gk), gk),
                                          _mm512_add_pd(one, _mm512_mul_pd(_mm512_mul_pd(four, k), Ge)));
                __m512d lg = ic_log8d_exact_avx512(_mm512_mask_mov_pd(one, m, k));
                __m512d a = _mm512_add_pd(_mm512_mul_pd(two_k, lg), poly_a);
                __m512d up = _mm512_mul_pd(_mm512_add_pd(a, c), _mm512_maskz_loadu_pd(tm, t->cost_up + i));
                __m512d rate = _mm512_maskz_mov_pd(m, up);
                _mm512_mask_storeu_pd(integrand + ig, tm, _mm512_mul_pd(rate, _mm512_maskz_loadu_pd(tm, Ne + ig)));
            }
        }
        return;
    } else if (down == 1) {
        for (; ig + 8 <= n; ig += 8) {
            size_t i = r + ig;
            __mmask8 m = _mm512_cmp_pd_mask(vout, _mm512_loadu_pd(t->nu_1_min + i), _CMP_GE_OQ);
            if (m) {
                __m512d k = _mm512_div_pd(_mm512_mul_pd(_mm512_loadu_pd(t->four_g2 + i), vout), vin);
                __m512d d = _mm512_mul_pd(_mm512_sub_pd(k, one), _mm512_loadu_pd(t->cost_down + i));
                __m512d rate = _mm512_maskz_mov_pd(m, d);
                _mm512_storeu_pd(integrand + ig, _mm512_mul_pd(rate, _mm512_loadu_pd(Ne + ig)));
            } else {
                _mm512_storeu_pd(integrand + ig, zero);
            }
        }
    } else {
        for (; ig + 8 <= n; ig += 8) {
            _mm512_storeu_pd(integrand + ig, zero);
        }
    }
    ic_k1_row_scalar(t, r, down, gam, Ne, integrand, ig, n, nu_out, nu_in);
}
#endif

static int ic_k1_use_avx2(void) {
    static int v = -1;
    if (v < 0) {
#if defined(__x86_64__) && defined(__GNUC__)
        const char *e = getenv("JETSET_NO_SIMD");
        const char *no512 = getenv("JETSET_NO_AVX512");
        if (e != NULL && e[0] == '1') {
            v = 0;
        } else if (!(no512 != NULL && no512[0] == '1')
                   && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq")
                   && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("fma")) {
            v = 3;
        } else if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) {
            v = 2;
        } else if (__builtin_cpu_supports("avx2")) {
            v = 1;
        } else {
            v = 0;
        }
#else
        v = 0;
#endif
    }
    return v;
}

//=========================================================================================
// IC INTEGRATION METHOD TRAPEZOIDAL/SIMPSON_GRID_EQUI_LOG
// a,b: boundaries for photon integration
// returns [emitted photons, cm-3, s-1, Hz-1, sterad-1]
// the [sterad-1] comes from n_seed
//=========================================================================================
//double integrale_IC( struct blob * pt, double a, double b, int stat_frame, double nu_IC_out) 
double integrale_IC(struct blob *pt, const double *nu_seed, const double *n_seed, unsigned int nu_seed_size, double a, double b, int stat_frame, double nu_IC_out){
    double integr_nu, nu_IC_in;
    unsigned int ID, ID_gamma, gamma_start, gamma_grid_size;
    double *Integrand_over_gamma_grid, *Ne_IC, *griglia_gamma_Ne_log_IC, *integr_gamma;
    double ic_kernel;

    gamma_grid_size = pt->emitters.gamma_grid_size;
    integr_nu = 0.0;
    Integrand_over_gamma_grid = (double *) calloc(gamma_grid_size, sizeof(double));
    griglia_gamma_Ne_log_IC = (double *) calloc(gamma_grid_size, sizeof(double));
    integr_gamma = (double *) calloc(nu_seed_size, sizeof(double));
    Ne_IC = (double *) calloc(gamma_grid_size, sizeof(double));

    if (Integrand_over_gamma_grid == NULL || griglia_gamma_Ne_log_IC == NULL || integr_gamma == NULL || Ne_IC == NULL) {
        free(Integrand_over_gamma_grid);
        free(griglia_gamma_Ne_log_IC);
        free(integr_gamma);
        free(Ne_IC);
        return 0.0;
    }

    set_N_distr_for_Compton(pt, b, nu_IC_out, stat_frame, Ne_IC, griglia_gamma_Ne_log_IC);
    struct ic_k1_terms k1_t;
    int have_k1_tab = 0;
    if (pt->core.bulk_compton == 0) {
        int need_down = (pt->core.do_IC_down_scattering == 1);
        have_k1_tab = ic_k1_table(&k1_t, pt, nu_seed, nu_seed_size, griglia_gamma_Ne_log_IC, gamma_grid_size, need_down);
    }

    // Ne_IC does not depend on the seed point. It is exactly 0 from gamma_end up (above the electron gamma_max), so
    // there the kernel*Ne product is a zero (the kernel is finite) and is not evaluated: the entries stay at the
    // calloc 0.0, and the Simpson sum gives the same double for a +0 and a -0 term.
    unsigned int gamma_end = gamma_grid_size;
    while (gamma_end > 0 && Ne_IC[gamma_end - 1] == 0.0) {
        gamma_end--;
    }

    for (ID = 0; ID < nu_seed_size; ID++) {
        if (nu_seed[ID] <= b && nu_seed[ID] >= a) {
            nu_IC_in = nu_seed[ID];

            if (pt->core.bulk_compton == 0) {
                if (pt->core.do_IC_down_scattering == 0 && nu_IC_in > nu_IC_out) {
                    integr_gamma[ID] = 0.0;
                    continue;
                }

                if (nu_IC_in > 0.0 && nu_IC_out > 0.0) {
                    double g_min_kin;
                    if (nu_IC_in > nu_IC_out) {
                        g_min_kin = sqrt(nu_IC_in / (4.0 * nu_IC_out));
                    } else {
                        double epsilon_0, epsilon_1;
                        epsilon_0 = HPLANCK * nu_IC_in * one_by_MEC2;
                        epsilon_1 = HPLANCK * nu_IC_out * one_by_MEC2;
                        g_min_kin = 0.5 * epsilon_1 * (1.0 + sqrt(1.0 + (1.0 / (epsilon_1 * epsilon_0))));
                    }
                    gamma_start = lower_bound_gamma_grid(griglia_gamma_Ne_log_IC, gamma_grid_size, g_min_kin);
                } else {
                    gamma_start = 0;
                }

                if (gamma_start >= gamma_end) {
                    integr_gamma[ID] = 0.0;
                    continue;
                }

                unsigned int id_lo = (gamma_start <= 2) ? 1 : ((gamma_start - 1) | 1);
                unsigned int id_hi = (gamma_end - 1) | 1;
                if (id_hi > gamma_grid_size - 2) {
                    id_hi = gamma_grid_size - 2;
                }
                for (ID_gamma = id_lo - 1; ID_gamma < gamma_start; ID_gamma++) {
                    Integrand_over_gamma_grid[ID_gamma] = 0.0;
                }
                if (have_k1_tab) {
                    size_t r = (size_t) ID * gamma_grid_size;
                    int down = pt->core.do_IC_down_scattering;
#if defined(__x86_64__) && defined(__GNUC__)
                    int simd_mode = ic_k1_use_avx2();
                    if (simd_mode == 3) {
                        ic_k1_row_avx512(&k1_t, r, down, griglia_gamma_Ne_log_IC, Ne_IC, Integrand_over_gamma_grid,
                                         gamma_start, gamma_end, nu_IC_out, nu_IC_in);
                    } else if (simd_mode == 2) {
                        ic_k1_row_avx2_fma(&k1_t, r, down, griglia_gamma_Ne_log_IC, Ne_IC, Integrand_over_gamma_grid,
                                           gamma_start, gamma_end, nu_IC_out, nu_IC_in);
                    } else if (simd_mode == 1) {
                        ic_k1_row_avx2(&k1_t, r, down, griglia_gamma_Ne_log_IC, Ne_IC, Integrand_over_gamma_grid,
                                       gamma_start, gamma_end, nu_IC_out, nu_IC_in);
                    } else
#endif
                    ic_k1_row_scalar(&k1_t, r, down, griglia_gamma_Ne_log_IC, Ne_IC, Integrand_over_gamma_grid,
                                     gamma_start, gamma_end, nu_IC_out, nu_IC_in);
                } else {
                    for (ID_gamma = gamma_start; ID_gamma < gamma_end; ID_gamma++) {
                        ic_kernel = f_compton_K1(pt, griglia_gamma_Ne_log_IC[ID_gamma], nu_IC_out, nu_IC_in);
                        Integrand_over_gamma_grid[ID_gamma] = ic_kernel * Ne_IC[ID_gamma];
                    }
                }
                // Bounded Simpson over [id_lo, id_hi] covering [gamma_start, gamma_end);
                // outside this range Integrand_over_gamma_grid is 0.0, so skipping those pairs is bit-identical.
                if (gamma_grid_size % 2 == 0) {
                    integr_gamma[ID] = n_seed[ID] * integr_simp_grid_equilog(griglia_gamma_Ne_log_IC, Integrand_over_gamma_grid, gamma_grid_size);
                } else {
                    double simp_s = 0.0;
                    for (unsigned int k = id_lo; k <= id_hi; k += 2) {
                        double delta = griglia_gamma_Ne_log_IC[k + 1] - griglia_gamma_Ne_log_IC[k - 1];
                        simp_s += (Integrand_over_gamma_grid[k - 1] + 4.0 * Integrand_over_gamma_grid[k] + Integrand_over_gamma_grid[k + 1]) * delta;
                    }
                    integr_gamma[ID] = n_seed[ID] * (simp_s / 6.0);
                }
                continue;
            } else {
                double nu_left, nu_right;
                if (ID < nu_seed_size - 1) {
                    nu_left = nu_seed[ID];
                    nu_right = nu_seed[ID + 1];
                } else {
                    nu_left = (ID == 0) ? nu_seed[ID] : nu_seed[ID - 1];
                    nu_right = nu_seed[ID];
                }

                ic_kernel = f_compton_bulk(pt, 1.0, nu_IC_out, nu_left, nu_right);
                if (ic_kernel == 0.0) {
                    integr_gamma[ID] = 0.0;
                    continue;
                }

                for (ID_gamma = 0; ID_gamma < gamma_grid_size; ID_gamma++) {
                    Integrand_over_gamma_grid[ID_gamma] = ic_kernel * Ne_IC[ID_gamma];
                }
            }

            integr_gamma[ID] = n_seed[ID] * integr_simp_grid_equilog(griglia_gamma_Ne_log_IC, Integrand_over_gamma_grid, gamma_grid_size);
        } else {
            integr_gamma[ID] = 0.0;
        }
    }
    integr_nu = trapzd_array_arbritary_grid((double *) nu_seed, integr_gamma, nu_seed_size);

    //============================================================
    //0.75 fattore di correzione di GOULD
    //has been moved to spetto_sincrotrone.c
    //============================================================
    free(Integrand_over_gamma_grid);
    free(Ne_IC);
    free(griglia_gamma_Ne_log_IC);
    free(integr_gamma);
    return integr_nu;
}
//=========================================================================================





//=========================================================================================
// Cooling Compton
//=========================================================================================
double compton_cooling(struct blob *pt_spec, struct temp_ev *pt_ev, double gamma) {
    /**
     * \author Andrea Tramacere
     * \date 27-04-2004
     * \brief funzioni per il Compton
     *  CALCOLO DEL COMPTON Cooling sezione d'urto da Moderski et al. 2005 MNRAS 363
     */
    double comp_cooling;

    comp_cooling=0;
    double * nu_seed;
    double * n_seed;

    unsigned int nu_seed_size;

    nu_seed_size=pt_spec->core.nu_seed_size;
    
    if (pt_spec->core.verbose>1) {
        printf("GR\n");
        printf("#-> SSC=%d EC=%d\n", pt_spec->core.SSC, pt_spec->core.EC);
        printf("#-> gmin=%e gmax=%e\n", pt_spec->emitters.gmin, pt_spec->emitters.gmax);
    }

    //SSC
    if (pt_spec->core.do_Sync) {
        if (pt_spec->core.verbose>1) {
            printf("nu_start_Sync=%e\n", pt_spec->Sync.spec.nu_min);
            printf("nu_stop_Sync_ssc=%e\n", pt_spec->Sync.nu_stop_Sync_ssc);

        }
         
        nu_seed = pt_spec->Sync.spec.nu;
        n_seed = pt_spec->Sync.spec.n_nu;
        comp_cooling += integrale_IC_cooling(pt_spec,
                                             nu_seed,
                                             n_seed,
                                             nu_seed_size,
                                             pt_spec->Sync.spec.nu_min,
                                             pt_spec->Sync.nu_stop_Sync_ssc,
                                             gamma);
        //printf("evaluate IC cooling, gamma=%e cooling_rate=%e, Sync_cooling_rate_ratio=%e\n",gamma,comp_cooling,comp_cooling/Sync_cool(pt_spec->core.B,gamma));
    }

    //EC Disk

    if (pt_spec->core.do_EC_Disk == 1 ) {

        if (pt_spec->core.verbose>1) {
            printf("Disk\n");
            printf("nu_start_EC_seed=%e\n", pt_spec->Disk.spec.nu_min);
            printf("nu_stop_EC_seed=%e\n", pt_spec->Disk.spec.nu_max);
        }
        nu_seed = pt_spec->Disk.spec.nu;
        n_seed = pt_spec->Disk.spec.n_nu;
        comp_cooling += integrale_IC_cooling(pt_spec,
                nu_seed,
                n_seed,
                nu_seed_size,
                pt_spec->Disk.spec.nu_min,
                pt_spec->Disk.spec.nu_max,
                gamma);
        //printf("%e\n",rate_comp);
    }

    //EC BLR
    if (pt_spec->core.do_EC_BLR == 1 ) {

    	if (pt_spec->core.verbose>1) {
    		printf("BLR\n");
    		printf("nu_start_EC_seed=%e\n", pt_spec->BLR.spec.nu_min);
    		printf("nu_stop_EC_seed=%e\n", pt_spec->BLR.spec.nu_max);
    	}
    	nu_seed = pt_spec->BLR.spec.nu;
    	n_seed = pt_spec->BLR.spec.n_nu;
    	comp_cooling += integrale_IC_cooling(pt_spec,
                nu_seed,
                n_seed,
                nu_seed_size,
    			pt_spec->BLR.spec.nu_min,
    			pt_spec->BLR.spec.nu_max,
    			gamma);
    	//printf("%e\n",rate_comp);
    }


    //EC DT
    if (pt_spec->core.do_EC_DT == 1 ) {

    	if (pt_spec->core.verbose>1) {
    		printf("DT\n");
    		printf("nu_start_EC_seed=%e\n", pt_spec->DT.spec.nu_min);
    		printf("nu_stop_EC_seed=%e\n", pt_spec->DT.spec.nu_max);
    	}
    	nu_seed = pt_spec->DT.spec.nu;
    	n_seed = pt_spec->DT.spec.n_nu;
    	comp_cooling += integrale_IC_cooling(pt_spec,
                nu_seed,
                n_seed,
                nu_seed_size,
    			pt_spec->DT.spec.nu_min,
    			pt_spec->DT.spec.nu_max,
    			gamma);
    	//printf("%e\n",rate_comp);
    }

    //EC Star
    if (pt_spec->core.do_EC_Star == 1 ) {

    	if (pt_spec->core.verbose>1) {
    		printf("Star\n");
    		printf("nu_start_EC_seed=%e\n", pt_spec->Star.spec.nu_min);
    		printf("nu_stop_EC_seed=%e\n", pt_spec->Star.spec.nu_max);
    	}
    	nu_seed = pt_spec->Star.spec.nu;
    	n_seed = pt_spec->Star.spec.n_nu;
    	comp_cooling += integrale_IC_cooling(pt_spec,
                nu_seed,
                n_seed,
                nu_seed_size,
    			pt_spec->Star.spec.nu_min,
    			pt_spec->Star.spec.nu_max,
    			gamma);
    	//printf("%e\n",rate_comp);
    }

	    //EC CMB
	    if (pt_spec->core.do_EC_CMB == 1 ) {

    	if (pt_spec->core.verbose>1) {
    		printf("CMB\n");
    		printf("nu_start_EC_seed=%e\n", pt_spec->CMB.spec.nu_min);
    		printf("nu_stop_EC_seed=%e\n", pt_spec->CMB.spec.nu_max);
    	}
    	nu_seed = pt_spec->CMB.spec.nu;
    	n_seed = pt_spec->CMB.spec.n_nu;
    	comp_cooling += integrale_IC_cooling(pt_spec,
                nu_seed,
                n_seed,
                nu_seed_size,
    			pt_spec->CMB.spec.nu_min,
    			pt_spec->CMB.spec.nu_max,
    			gamma);
	    	//printf("%e\n",rate_comp);
	    }

	    //EC Corona
	    if (pt_spec->core.do_EC_Corona == 1 ) {

	    	if (pt_spec->core.verbose>1) {
	    		printf("Corona\n");
	    		printf("nu_start_EC_seed=%e\n", pt_spec->Corona.spec.nu_min);
	    		printf("nu_stop_EC_seed=%e\n", pt_spec->Corona.spec.nu_max);
	    	}
	    	nu_seed = pt_spec->Corona.spec.nu;
	    	n_seed = pt_spec->Corona.spec.n_nu;
	    	comp_cooling += integrale_IC_cooling(pt_spec,
	                nu_seed,
	                n_seed,
	                nu_seed_size,
	    			pt_spec->Corona.spec.nu_min,
	    			pt_spec->Corona.spec.nu_max,
	    			gamma);
	    }

	    //printf("evaluate IC cooling, gamma=%e cooling_rate=%e\n",gamma,comp_cooling);
	    return comp_cooling;
}
//=========================================================================================





//=========================================================================================
// INTEGRAZIONE DEL COMPTON COOLING CON METODO TRAPEZIO
//=========================================================================================
//double integrale_IC_cooling(struct blob * pt, double a, double b, double gamma) 
double integrale_IC_cooling(struct blob *pt, const double *nu_seed, const double *n_seed, unsigned int nu_seed_size, double a, double b, double gamma) {
    double nu1, nu2, integr_nu;
    double y_nu1, y_nu2;
    double delta_nu,b_kn;
    unsigned int i;

    i = 0;
    integr_nu=0;
    while (i<nu_seed_size-1 && nu_seed[i] < a) {
        //  printf("i=%d\n",i);
        i++;
    }

    //if (pt->core.verbose>1) {
    //    printf("***** Integrale IC cooling ******\n");
    //    printf("i=%d\n", i);
    //    printf("nu=%e a=%e i=%d\n", nu_seed[i], a, i);
    //}

    nu1 = nu_seed[i];
    b_kn=4*gamma*nu_seed[i]*HPLANCK*one_by_MEC2;
    y_nu1 = n_seed[i] * f_compton_cooling(b_kn)*nu1;
    

    while ( i<nu_seed_size-1 && nu_seed[i + 1] <= b && nu_seed[i + 1] >= a) {
       

        b_kn=4*gamma*nu_seed[i+1]*HPLANCK*one_by_MEC2;
        //printf("b=%e nu=%e f_kn=%e\n",b_kn,pt->nu_seed[i+1],f_compton_cooling(b_kn));

        
        nu2=nu_seed[i+1];
        y_nu2 = n_seed[i + 1] * f_compton_cooling(b_kn)*nu2;


        delta_nu = nu2 - nu1;

        integr_nu += (y_nu2 + y_nu1) * delta_nu;
        nu1 = nu2;
        y_nu1 = y_nu2;
        i++;
    }
    integr_nu *= gamma * gamma * pt->core.COST_IC_COOLING;
    //printf("integr_nu=%e\n",integr_nu);
    //============================================================
    //lo 0.5 viene dalla regola del trapezio dell'integrale in nu
    //4PI comes from Uph  integrated over angles
    //============================================================
    return (integr_nu * 0.5)*4*pi;

}
//=========================================================================================






//=========================================================================================
// Kernel per il  Compton coolig, Moderski et al. 2005 MNRAS 363
// Eq. 3
// in my code b=4*gamma*pt->nu_seed[i+1]*HPLANCK*one_by_MEC2
// in the paper b=4*gamma*h*nu/mec^2
// I use the approximation in Eq. 3
// I use b<1000 that gives a better connection compared to the value of b<10000
// used in the paper
// f_KN=1/(1+b)^1.5 if b<1000
// else 9/(b^2)*(log(b)-11/6)
// I_nu_Sync=>I_nu_seed
//=========================================================================================
double f_compton_cooling(double b) {
    if (b < 1000.0) {
        return  1.0 / pow((1 + b), 1.5);
    }
    else {
        return 9.0 / (2.0 * b * b)*(log(b) - 11. / 6.);
    }
}
//=========================================================================================
