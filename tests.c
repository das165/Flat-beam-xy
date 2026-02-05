#include "tests.h"
#include "collision.h" 
#include "config.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static double* alloc_history(int size) {
    double* ptr = (double*)calloc(size, sizeof(double));
    if(!ptr) printf("Error allocating history array.\n");
    return ptr;
}

tests* create_tests(void) {
    tests* test = (tests*)malloc(sizeof(tests));
    if (test == NULL) return NULL;

    test->total_steps = TOTAL_STEPS;
    test->total_slices = nsl;

    int size_2d = nsl * TOTAL_STEPS;

    test->lumi = alloc_history(TOTAL_STEPS);
    
    test->rmse = alloc_history(size_2d);
    test->rmsp = alloc_history(size_2d);
    test->emite = alloc_history(size_2d);
    test->emitp = alloc_history(size_2d);
    test->ebc = alloc_history(size_2d);
    test->pbc = alloc_history(size_2d);

    test->rmsx_e = alloc_history(size_2d);
    test->rmsx_p = alloc_history(size_2d);
    test->emitx_e = alloc_history(size_2d);
    test->emitx_p = alloc_history(size_2d);

    test->wcente = alloc_history(size_2d);
    test->wcentp = alloc_history(size_2d);
    test->ytre = alloc_history(size_2d);
    test->ytrp = alloc_history(size_2d);
   
    return test;
}

// Helper to calc moments: <u^2>, <u*pu>, <pu^2>, centroid
void calculate_moments(const Beam* b, int slice_index, double* u_arr, double* pu_arr, double* results) {
    double sum_u = 0, sum_pu = 0, sum_u2 = 0, sum_upu = 0, sum_pu2 = 0;
    
    double* u_slice = u_arr + (slice_index * nmp);
    double* pu_slice = pu_arr + (slice_index * nmp);

    for(int j=0; j<nmp; j++) {
        double u = u_slice[j];
        double pu = pu_slice[j];
        sum_u += u;
        sum_pu += pu;
        sum_u2 += u*u;
        sum_upu += u*pu;
        sum_pu2 += pu*pu;
    }
    double N = (double)nmp;
    results[0] = sum_u / N; // <u>
    results[1] = sum_u2 / N; // <u^2>
    results[2] = sum_upu / N; // <u*pu>
    results[3] = sum_pu2 / N; // <pu^2>
    results[4] = sum_pu / N; // <pu>
}

void record_step(tests* test, int step_k, const Beam* beam_e, const Beam* beam_p, double inst_lumi) {
    if(test == NULL) return;
    if(step_k<0 || step_k >= test->total_steps) return;

    test->lumi[step_k] = inst_lumi;

    for (int i = 0; i < nsl; i++) {
        int idx = step_k * nsl + i;

        // --- Electrons ---
        double mom_y[5], mom_x[5];
        calculate_moments(beam_e, i, beam_e->y, beam_e->py, mom_y);
        calculate_moments(beam_e, i, beam_e->x, beam_e->px, mom_x);

        // Vertical
        test->ebc[idx] = mom_y[0]; // Centroid
        double var_y = mom_y[1] - mom_y[0]*mom_y[0];
        test->rmse[idx] = (var_y > 0) ? sqrt(var_y) : 0.0;
        double var_yp = mom_y[3] - mom_y[4]*mom_y[4];
        double cov_y_yp = mom_y[2] - mom_y[0]*mom_y[4];
        double intrinsic_emit_y = sqrt(var_y*var_yp-(cov_y_yp*cov_y_yp));
        test->emite[idx] = (intrinsic_emit_y > 0) ? intrinsic_emit_y : 0.0;

        // Horizontal
        double var_x = mom_x[1] - mom_x[0]*mom_x[0];
        test->rmsx_e[idx] = (var_x > 0) ? sqrt(var_x) : 0.0;
        double var_xp = mom_x[3] - mom_x[4]*mom_x[4];
        double cov_x_xp = mom_x[2] - mom_x[0]*mom_x[4];
        double intrinsic_emit_x = sqrt(var_x*var_xp-(cov_x_xp*cov_x_xp));
        test->emitx_e[idx] = (intrinsic_emit_x > 0) ? intrinsic_emit_x : 0.0;

        // --- Positrons ---
        double pmom_y[5], pmom_x[5];
        calculate_moments(beam_p, i, beam_p->y, beam_p->py, pmom_y);
        calculate_moments(beam_p, i, beam_p->x, beam_p->px, pmom_x);

        // Vertical
        test->pbc[idx] = pmom_y[0];
        double pvar_y = pmom_y[1] - pmom_y[0]*pmom_y[0];
        test->rmsp[idx] = (pvar_y > 0) ? sqrt(pvar_y) : 0.0;
        double pvar_yp = pmom_y[3] - pmom_y[4]*pmom_y[4];
        double pcov_y_yp = pmom_y[2] - pmom_y[0]*pmom_y[4];
        double pintrinsic_emit_y = sqrt(pvar_y*pvar_yp-(pcov_y_yp*pcov_y_yp));
        test->emitp[idx] = (pintrinsic_emit_y > 0) ? pintrinsic_emit_y : 0.0;

        // Horizontal
        double pvar_x = pmom_x[1] - pmom_x[0]*pmom_x[0];
        test->rmsx_p[idx] = (pvar_x > 0) ? sqrt(pvar_x) : 0.0;
        double pvar_xp = pmom_x[3] - pmom_x[4]*pmom_x[4];
        double pcov_x_xp = pmom_x[2] - pmom_x[0]*pmom_x[4];
        double pintrinsic_emit_x = sqrt(pvar_x*pvar_xp-(pcov_x_xp*pcov_x_xp));
        test->emitx_p[idx] = (pintrinsic_emit_x > 0) ? pintrinsic_emit_x : 0.0;
        
        // Tracer
        int tracer_idx = i * nmp + 0; 
        test->ytre[idx] = beam_e->y[tracer_idx];
        test->ytrp[idx] = beam_p->y[tracer_idx];
    }
}

void destroy_tests(tests* test) {
    if (test == NULL) return;
    free(test->lumi);
    free(test->rmse); free(test->rmsp);
    free(test->emite); free(test->emitp);
    free(test->rmsx_e); free(test->rmsx_p);
    free(test->emitx_e); free(test->emitx_p);
    free(test->ebc); free(test->pbc);
    free(test->wcente); free(test->wcentp);
    free(test->ytre); free(test->ytrp);
    free(test);
}

void save_tests_to_csv(const tests* test, const char* filename) {
    if(test == NULL) return;

    FILE* f = fopen(filename, "w");
    if (f == NULL) return;

    fprintf(f, "step,slice,rms_ye,rms_yp,rms_xe,rms_xp,emit_ye,emit_yp,emit_xe,emit_xp,cent_ye,cent_yp,w_e,w_p,tracer_ye,tracer_yp\n");

    for (int k = 0; k < TOTAL_STEPS; k++) { 
        for (int i = 0; i < nsl; i++) {   
            int idx = k * nsl + i;
            
            fprintf(f, "%d,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                    k, i,
                    test->rmse[idx], test->rmsp[idx],
                    test->rmsx_e[idx], test->rmsx_p[idx],
                    test->emite[idx], test->emitp[idx],
                    test->emitx_e[idx], test->emitx_p[idx],
                    test->ebc[idx], test->pbc[idx],
                    test->wcente[idx], test->wcentp[idx],
                    test->ytre[idx], test->ytrp[idx]
            );
        }
    }
    fclose(f);
    printf("Saved slice data to %s\n", filename);
}

void save_final_phasespace(const Beam* beam, const char* filename) {
    if (beam == NULL) return;
    FILE* f = fopen(filename, "w");
    if (f == NULL) {
        printf("Error opening %s\n", filename);
        return;
    }
    fprintf(f, "slice_index,particle_index,x_m,px_rad,y_m,py_rad\n");
    for (int i = 0; i < nsl; i++) {
        for (int j = 0; j < nmp; j++) {
            int idx = i * nmp + j;
            fprintf(f, "%d,%d,%.10e,%.10e,%.10e,%.10e\n",
                    i, j,
                    beam->x[idx], beam->px[idx],
                    beam->y[idx], beam->py[idx]
            );
        }
    }
    fclose(f);
    printf("Saved phase space to %s\n", filename);
}

void plot_emittance_gnuplot(const char* csv_filename) {
    // Open a pipe to gnuplot
    // -persistent means the window stays open after C exits
    FILE *gnuplot = popen("gnuplot -persistent", "w"); 

    if (!gnuplot) {
        printf("Error: Gnuplot not found. Is it installed?\n");
        return;
    }

    // Send commands to gnuplot
    fprintf(gnuplot, "set title 'Emittance change over collision'\n");
    fprintf(gnuplot, "set datafile separator ','\n"); // Important for CSV
    fprintf(gnuplot, "set xlabel 'Step'\n");
    fprintf(gnuplot, "set ylabel 'Vertical emittance y(m)'\n");
    fprintf(gnuplot, "set grid\n");
    
    fprintf(gnuplot, "plot for [i=0:%d] '%s' using 1:7:(i) every %d::i with lines lc palette notitle\n", 
            nsl-1, csv_filename, nsl);

    printf("Plotting y-emittance via Gnuplot...\n");
    pclose(gnuplot);
}

void plot_final_phasespaces(const char* csv_filename) {
    
    int head = 0;
    int mid = nz;        
    int tail = 2*nz;     

    //vertical phase space
    FILE *gp_y = popen("gnuplot -persistent", "w");
  if (gp_y) {
        fprintf(gp_y, "set title 'Vertical Phase Space (y, py)'\n");
        fprintf(gp_y, "set datafile separator ','\n");
        fprintf(gp_y, "set xlabel 'Position y [m]'\n");
        fprintf(gp_y, "set ylabel 'Momentum py [rad]'\n");
        fprintf(gp_y, "set grid\n");

        // Columns: 1=Slice, 5=x, 6=px
        fprintf(gp_y, "plot '%s' using 5:($1==%d ? $6 : 1/0) pt 7 ps 0.5 lc rgb 'blue' title 'Head (Slice %d)', \
                             '' using 5:($1==%d ? $6 : 1/0) pt 7 ps 0.5 lc rgb 'forest-green' title 'Mid (Slice %d)', \
                             '' using 5:($1==%d ? $6 : 1/0) pt 7 ps 0.5 lc rgb 'red' title 'Tail (Slice %d)'\n",
                csv_filename, 
                head, head, 
                mid, mid, 
                tail, tail);

        pclose(gp_y);
    }

    //horizontal phase space
    FILE *gp_x = popen("gnuplot -persistent", "w");
    if (gp_x) {
        fprintf(gp_x, "set title 'Horizontal Phase Space (x, px)'\n");
        fprintf(gp_x, "set datafile separator ','\n");
        fprintf(gp_x, "set xlabel 'Position x [m]'\n");
        fprintf(gp_x, "set ylabel 'Momentum px [rad]'\n");
        fprintf(gp_x, "set grid\n");

        // Columns: 1=Slice, 3=x, 4=px
        fprintf(gp_x, "plot '%s' using 3:($1==%d ? $4 : 1/0) pt 7 ps 0.5 lc rgb 'blue' title 'Head (Slice %d)', \
                             '' using 3:($1==%d ? $4 : 1/0) pt 7 ps 0.5 lc rgb 'forest-green' title 'Mid (Slice %d)', \
                             '' using 3:($1==%d ? $4 : 1/0) pt 7 ps 0.5 lc rgb 'red' title 'Tail (Slice %d)'\n",
                csv_filename, 
                head, head, 
                mid, mid, 
                tail, tail);

        pclose(gp_x);
    }
    
    printf("Plotting phase space windows via Gnuplot...\n");
}

void plot_trajectory_braid(const char* csv_filename) {
    // Open a persistent pipe to Gnuplot
    // 'gnuplot -p' keeps the window open after the command finishes
    FILE *gp = popen("gnuplot -persistent", "w");

    if (gp == NULL) {
        printf("Error: Could not open pipe to Gnuplot.\n");
        return;
    }

    // 1. Setup the Plot Styling
    fprintf(gp, "set title 'Beam-Beam Pinch: Vertical Trajectories (All Slices)'\n");
    fprintf(gp, "set datafile separator ','\n");       // Handle CSV
    fprintf(gp, "set xlabel 'Step (z)'\n");
    fprintf(gp, "set ylabel 'Vertical Position y [m]'\n");
    fprintf(gp, "set grid\n");
    
    // Optional: Zoom in on the interaction region if desired
    // fprintf(gp, "set xrange [0:200]\n"); 

    // 2. The Plot Command
    // We use a Gnuplot 'for' loop to plot a separate line for each slice.
    // 'every nsl::i' means: "Take every nsl-th line, starting at index i"
    // Column 1 is Step, Column 15 is tracer_ye (based on your save_tests_to_csv)
    
    // Note: We use 'notitle' to avoid a legend with 100 entries.
    // We use 'lc variable' (line color variable) or 'palette' to color by slice index.
    
    fprintf(gp, "plot for [i=0:%d] '%s' using 1:15:(i) every %d::i with lines lc palette notitle\n", 
            nsl-1, csv_filename, nsl);

    printf("Plotting trajectories via Gnuplot...\n");
    pclose(gp);
}