/* #include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#include "constants.h"
#include "config.h"
#include "beam.h"
#include "collision.h"
#include "tests.h"

int main(void) {

//random number generator seed
srand(time(NULL));

//calculate derived parameters

//lorentz factor
const double gamma = ebeam * 1000.0/ mec2;

//geometric emittances
const double epsilon_y = eyn / gamma;
const double epsilon_x = exn / gamma;

//initial beam size
const double sigma_y0 = sqrt(epsilon_y*beta_y0);
const double sigma_x0 = sqrt(epsilon_x* beta_x0);

//initial disp
const double disp_y = sigma_y0 * disp;
const double delta_x =sigma_x0 * x_sigma;

//beam charge parameters
const double ne = nq / (1.0 - chargeaas);
const double np = nq * (1.0 - chargeaas);

//total interaction length and step size 
const double dz = bn * sigma_z/ (double)nz ;
const double ds = dz / 2.0;

//histogram parameters
const double y_max = sigma_ymax * sigma_y0;
const double x_max = sigma_xmax * sigma_x0;
const double bin_size_y = (2.0 * y_max )/ (double)nbin;
const double bin_size_x = (2.0 * x_max )/ (double)nbin_x;

// geometric luminosity
const double lumig = f_col * ne * np / (4.0 * M_PI * sigma_y0 * sigma_x0 * 1.0e4); // 1.0e4 for cm^2

printf("\n--- 2D PIC Simulation Parameters ---\n");
printf("  Grid: %d x %d bins\n", nbin_x, nbin);
printf("  Range X: +/- %.2f sigma_x (dx = %.2e m)\n", sigma_xmax, bin_size_x);
printf("  Range Y: +/- %.2f sigma_y (dy = %.2e m)\n", sigma_ymax, bin_size_y);
printf("  Particles per slice (NMP): %d\n", nmp);
printf("  Gamma: %.2e\n", gamma);
printf("  Lumi (Geom): %.2e\n", lumig);
printf("------------------------------------\n\n");

//create, initialize beams
Beam* electrons = create_beam();
Beam* positrons = create_beam();

if (electrons == NULL || positrons == NULL) {
    printf("ERROR: failed to create beams.\n");
    destroy_beam(electrons); 
    destroy_beam(positrons);
    return EXIT_FAILURE;
}

initialize_beam_distribution(electrons, gamma, epsilon_y, disp_y, epsilon_x, delta_x);
initialize_beam_distribution(positrons, gamma, epsilon_y, -disp_y, epsilon_x, delta_x);

// calculate field scaling factors

// calculate Gaussian normalization factor
double sum_weights_e = 0.0;
for (int i = 0; i < nsl; i++) {
    sum_weights_e += electrons->q_slice[i];
}
double sum_weights_p = 0.0;
for (int i = 0; i < nsl; i++) {
    sum_weights_p += positrons->q_slice[i];
}

// normalize q_slice arrays
for (int i = 0; i < nsl; i++) {
    electrons->q_slice[i] /= sum_weights_e;
    positrons->q_slice[i] /= sum_weights_p;
}

//constant factor
double geometric_factor = (4.0 * M_PI *re) / (gamma * (double)nmp * bin_size_x * bin_size_y);

// electrons
for (int i=0; i<nsl; i++) {
    double fz = electrons->q_slice[i];
    double n_real_per_slice = ne * fz; // real particles in this slice

    electrons->q_slice[i] = n_real_per_slice * geometric_factor;
}

// positrons
for (int i=0; i<nsl; i++) {
    double fz = positrons->q_slice[i];
    double n_real_per_slice = np * fz; // real particles in this slice

    positrons->q_slice[i] = n_real_per_slice * geometric_factor;
}


tests* test_data = create_tests();

//main simulation loop 1: approaching

int ncl = 0; //step counter

for (int k = 1; k <= nsl; k++ ) {

    drift_beam_2D(electrons, ds/2.0);
    drift_beam_2D(positrons, ds/2.0);

    double total_lumi_step = 0.0;

    for (int i = 1; i <= k; i++) {
        int int_partner = k + 1 - i;

        //convert to 0 indexing
        int e_slice_idx = i-1;
        int p_slice_idx = int_partner - 1;

        //flat 2-D indexing
        int flat_idx_e = ncl * nsl + e_slice_idx;
        int flat_idx_p = ncl * nsl + p_slice_idx;
        int center_idx = (nbin/2) * nbin_x + (nbin_x/2);

        //bin particles 
        int e_binned = bin_slice_particles_2D(electrons, e_slice_idx, y_max, bin_size_y, x_max, bin_size_x);
        int p_binned = bin_slice_particles_2D(positrons, p_slice_idx, y_max, bin_size_y, x_max, bin_size_x);

        //calcualte fields
        calculate_slice_field_2D(electrons, bin_size_x, bin_size_y);
        calculate_slice_field_2D(positrons, bin_size_x, bin_size_y);

        //calculate luminosity
        double overlap = calculate_slice_luminosity(electrons, positrons);
        total_lumi_step += overlap;

        test_data->wcente[flat_idx_e] = electrons->potential_2d[center_idx];
        test_data->wcentp[flat_idx_p] = positrons->potential_2d[center_idx];

        //apply kicks
        apply_kick_to_slice_2D(electrons, e_slice_idx, positrons, y_max, bin_size_y, x_max, bin_size_x);
        apply_kick_to_slice_2D(positrons, p_slice_idx, electrons, y_max, bin_size_y, x_max, bin_size_x);

        }

        //record step data
        record_step(test_data, ncl, electrons, positrons, total_lumi_step);

        //drift all particles
        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        if (ncl % 10 == 0) printf("Step %d / %d complete.\n", ncl, TOTAL_STEPS);
        ncl++; // Increment master step counter
    }

    printf("Reached the center\n");
    printf("Running simulation (Phase 2: Separating)...\n");

    // main simulation loop: separating 
    for (int k = 2; k <= nsl; k++) {

        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        double total_lumi_step = 0.0;

        for (int i = k; i <= nsl; i++) {
        int int_partner = k + nsl - i;

        int e_slice_idx = i-1;
        int p_slice_idx = int_partner - 1;

        int flat_idx_e = ncl * nsl + e_slice_idx;
        int flat_idx_p = ncl * nsl + p_slice_idx;
        int center_idx = (nbin/2) * nbin_x + (nbin_x/2);

        //bin particles 
        int e_binned = bin_slice_particles_2D(electrons, e_slice_idx, y_max, bin_size_y, x_max, bin_size_x);
        int p_binned = bin_slice_particles_2D(positrons, p_slice_idx, y_max, bin_size_y, x_max, bin_size_x);

        //calcualte fields
        calculate_slice_field_2D(electrons, bin_size_x, bin_size_y);
        calculate_slice_field_2D(positrons, bin_size_x, bin_size_y);

        //calculate luminosity
        double overlap = calculate_slice_luminosity(electrons, positrons);
        total_lumi_step += overlap;

        test_data->wcente[flat_idx_e] = electrons->potential_2d[center_idx];
        test_data->wcentp[flat_idx_p] = positrons->potential_2d[center_idx];

        //apply kicks
        apply_kick_to_slice_2D(electrons, e_slice_idx, positrons, y_max, bin_size_y, x_max, bin_size_x);
        apply_kick_to_slice_2D(positrons, p_slice_idx, electrons, y_max, bin_size_y, x_max, bin_size_x);
        }

        //record step data
        record_step(test_data, ncl, electrons, positrons, total_lumi_step);

        //drift all particles
        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        if (ncl % 10 == 0) printf("Step %d / %d complete.\n", ncl, TOTAL_STEPS);
        ncl++; // Increment master step counter

    }

    printf("Simulation finished\n");

    save_tests_to_csv(test_data, "results_slice_data.csv");
    
    double field_overlap = 0.0;
    for(int k=0; k < TOTAL_STEPS; k++) {
        field_overlap += test_data->lumi[k];
    }
  
    
    // new cell area
    double area  = bin_size_x * bin_size_y;
    //scaling factor to be removed
    double factor = (4 * M_PI * re)/ gamma;
    
    double final_lumi = f_col * (field_overlap*area) / (factor * factor);

    final_lumi /= 1.0e4; 

    printf("\n--- Final Results ---\n");
    printf("Raw Overlap Sum: %.4e\n", field_overlap);
    printf("Physical Factor: %.4e\n", factor);
    printf("Estimated Luminosity: %.4e [1/cm^2/sec]\n", final_lumi);
    printf("Geometric Luminosity: %.4e [1/cm^2/sec]\n", lumig);
    printf("Ratio (L / L0): %.4f\n", final_lumi / lumig);

    printf("--- Saving final particle data --- \n");
    save_final_phasespace(electrons, "phasespace_e.csv");
    save_final_phasespace(positrons, "phasespace_p.csv");

    plot_final_phasespaces("phasespace_e.csv");
    //plot_final_phasespaces("phasespace_p.csv");
    plot_emittance_gnuplot("results_slice_data.csv");
    plot_trajectory_braid("results_slice_data.csv");

    // Cleanup
    destroy_beam(electrons);
    destroy_beam(positrons);
    destroy_tests(test_data);

    printf("--- Shutdown complete ---\n");
    return 0;

}
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#include "constants.h"
#include "config.h"
#include "beam.h"
#include "collision.h"
#include "tests.h"

int main(void) {

    // random number generator seed
    srand(time(NULL));

    // --- Derived Parameters ---

    // Lorentz factor
    const double gamma = ebeam * 1000.0 / mec2;

    // Geometric emittances (normalized -> geometric)
    const double epsilon_y = eyn / gamma;
    const double epsilon_x = exn / gamma;

    // Initial beam size (for setup only)
    const double sigma_y0 = sqrt(epsilon_y * beta_y0);
    const double sigma_x0 = sqrt(epsilon_x * beta_x0);

    // Initial displacements
    const double disp_y = sigma_y0 * disp;
    const double delta_x = sigma_x0 * x_sigma;

    // Beam charge parameters (Total N per bunch)
    const double ne = nq / (1.0 - chargeaas);
    const double np = nq * (1.0 - chargeaas);

    // Step size parameters
    const double dz = bn * sigma_z / (double)nz;
    const double ds = dz / 2.0;

    // Geometric luminosity (L0) for reference
    const double lumig = f_col * ne * np / (4.0 * M_PI * sigma_y0 * sigma_x0 * 1.0e4); // 1.0e4 for cm^2

    printf("\n--- 2D Strong-Strong Simulation (Bassetti-Erskine) ---\n");
    printf("  Slices: %d\n", nsl);
    printf("  Particles per slice (NMP): %d\n", nmp);
    printf("  Gamma: %.2e\n", gamma);
    printf("  Reference Lumi (L0): %.2e [1/cm^2/s]\n", lumig);
    printf("  Disruption (Dy ~ %.1f)\n", (2.0 * ne * re * sigma_z) / (gamma * sigma_y0 * sigma_x0)); 
    printf("--------------------------------------------------------\n\n");

    // --- Create and Initialize Beams ---
    Beam* electrons = create_beam();
    Beam* positrons = create_beam();

    if (electrons == NULL || positrons == NULL) {
        printf("ERROR: failed to create beams.\n");
        return EXIT_FAILURE;
    }

    initialize_beam_distribution(electrons, gamma, epsilon_y, disp_y, epsilon_x, delta_x);
    initialize_beam_distribution(positrons, gamma, epsilon_y, -disp_y, epsilon_x, delta_x);

    // --- Normalize Charge Arrays ---
    
    // Calculate weights for Gaussian longitudinal profile
    double sum_weights_e = 0.0;
    double sum_weights_p = 0.0;
    for (int i = 0; i < nsl; i++) {
        sum_weights_e += electrons->q_slice[i];
        sum_weights_p += positrons->q_slice[i];
    }

    // Assign ACTUAL particle count to each slice
    // q_slice[i] now holds N_electrons in that slice
    for (int i = 0; i < nsl; i++) {
        double fz_e = electrons->q_slice[i] / sum_weights_e;
        double fz_p = positrons->q_slice[i] / sum_weights_p;
        
        electrons->q_slice[i] = ne * fz_e;
        positrons->q_slice[i] = np * fz_p;
    }

    tests* test_data = create_tests();
    int ncl = 0; // Master step counter
    double total_accumulated_lumi = 0.0;

    printf("Starting collision...\n");

    // --- Phase 1: Approaching ---
    for (int k = 1; k <= nsl; k++) {

        // Drift half-step
        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        double step_lumi = 0.0;

        // Loop over colliding pairs
        for (int i = 1; i <= k; i++) {
            int int_partner = k + 1 - i;
            
            int e_slice_idx = i - 1;
            int p_slice_idx = int_partner - 1;

            // 1. Calculate Moments (Sigma and Centroids)
            double sx_e, sy_e, mx_e, my_e;
            double sx_p, sy_p, mx_p, my_p;

            calculate_slice_moments(electrons, e_slice_idx, &mx_e, &sx_e, &my_e, &sy_e);
            calculate_slice_moments(positrons, p_slice_idx, &mx_p, &sx_p, &my_p, &sy_p);

            // 2. Analytic Luminosity
            double lumi_pair = calculate_luminosity_gaussian(electrons->q_slice[e_slice_idx], 
                                                             positrons->q_slice[p_slice_idx],
                                                             sx_e, sy_e, mx_e, my_e,
                                                             sx_p, sy_p, mx_p, my_p);
            step_lumi += lumi_pair;

            // 3. Apply Bassetti-Erskine Kicks
            // Kick electrons (source = positrons)
            apply_kick_BE(electrons, e_slice_idx, 
                          positrons->q_slice[p_slice_idx], sx_p, sy_p, mx_p, my_p, gamma);

            // Kick positrons (source = electrons)
            apply_kick_BE(positrons, p_slice_idx, 
                          electrons->q_slice[e_slice_idx], sx_e, sy_e, mx_e, my_e, gamma);
            
            // (Optional) Record "potential at center" for diagnostic compatibility
            // Since we don't have a grid, we just store 0 or could calc analytical potential.
            int flat_idx_e = ncl * nsl + e_slice_idx;
            int flat_idx_p = ncl * nsl + p_slice_idx;
            test_data->wcente[flat_idx_e] = 0.0; 
            test_data->wcentp[flat_idx_p] = 0.0;
        }

        // Record Data
        record_step(test_data, ncl, electrons, positrons, step_lumi);
        total_accumulated_lumi += step_lumi;

        // Drift half-step
        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        if (ncl % 10 == 0) printf("Step %d / %d (Approaching)\n", ncl, TOTAL_STEPS);
        ncl++;
    }

    printf("Reached center. Phase 2: Separating...\n");

    // --- Phase 2: Separating ---
    for (int k = 2; k <= nsl; k++) {

        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        double step_lumi = 0.0;

        for (int i = k; i <= nsl; i++) {
            int int_partner = k + nsl - i;
            
            int e_slice_idx = i - 1;
            int p_slice_idx = int_partner - 1;

            // 1. Moments
            double sx_e, sy_e, mx_e, my_e;
            double sx_p, sy_p, mx_p, my_p;

            calculate_slice_moments(electrons, e_slice_idx, &mx_e, &sx_e, &my_e, &sy_e);
            calculate_slice_moments(positrons, p_slice_idx, &mx_p, &sx_p, &my_p, &sy_p);

            // 2. Luminosity
            double lumi_pair = calculate_luminosity_gaussian(electrons->q_slice[e_slice_idx], 
                                                             positrons->q_slice[p_slice_idx],
                                                             sx_e, sy_e, mx_e, my_e,
                                                             sx_p, sy_p, mx_p, my_p);
            step_lumi += lumi_pair;

            // 3. Kicks
            apply_kick_BE(electrons, e_slice_idx, 
                          positrons->q_slice[p_slice_idx], sx_p, sy_p, mx_p, my_p, gamma);

            apply_kick_BE(positrons, p_slice_idx, 
                          electrons->q_slice[e_slice_idx], sx_e, sy_e, mx_e, my_e, gamma);
            
            // Diagnostics
            int flat_idx_e = ncl * nsl + e_slice_idx;
            int flat_idx_p = ncl * nsl + p_slice_idx;
            test_data->wcente[flat_idx_e] = 0.0;
            test_data->wcentp[flat_idx_p] = 0.0;
        }

        record_step(test_data, ncl, electrons, positrons, step_lumi);
        total_accumulated_lumi += step_lumi;

        drift_beam_2D(electrons, ds/2.0);
        drift_beam_2D(positrons, ds/2.0);

        if (ncl % 10 == 0) printf("Step %d / %d (Separating)\n", ncl, TOTAL_STEPS);
        ncl++;
    }

    printf("Simulation finished.\n");

    // --- Final Results ---
    
    save_tests_to_csv(test_data, "results_slice_data.csv");

    // Convert raw luminosity sum to physical units
    // L = f_col * Sum(L_pair) / 10^4 (for cm^-2)
    // Note: 'calculate_luminosity_gaussian' returns the raw N1*N2*overlap for one collision.
    double final_lumi = f_col * total_accumulated_lumi / 1.0e4;

    printf("\n--- Final Results ---\n");
    printf("Accumulated Raw Overlap: %.4e\n", total_accumulated_lumi);
    printf("Estimated Luminosity: %.4e [1/cm^2/sec]\n", final_lumi);
    printf("Geometric Luminosity: %.4e [1/cm^2/sec]\n", lumig);
    printf("Enhancement Factor (L / L0): %.4f\n", final_lumi / lumig);

    printf("--- Saving final particle data --- \n");
    save_final_phasespace(electrons, "phasespace_e.csv");
    save_final_phasespace(positrons, "phasespace_p.csv");

    // Plots
    plot_final_phasespaces("phasespace_e.csv");
    plot_emittance_gnuplot("results_slice_data.csv");
    plot_trajectory_braid("results_slice_data.csv");

    // Cleanup
    destroy_beam(electrons);
    destroy_beam(positrons);
    destroy_tests(test_data);

    printf("--- Shutdown complete ---\n");
    return 0;
}












  