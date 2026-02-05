#ifndef TESTS_H
#define TESTS_H

#include "beam.h"
#include "collision.h"

#define TOTAL_STEPS (2*nsl - 1)

typedef struct {

    int total_steps; 
    int total_slices; 

    // 1-D array
    double* lumi; // total luminosity at step k 

    // 2-D arrays [step * nsl + slice]
    
    // Vertical Diagnostics
    double* rmse; 
    double* rmsp; 
    double* emite; // Geometric vertical emittance (e)
    double* emitp; // Geometric vertical emittance (p)
    double* ebc;   // centroid y
    double* pbc;   

    // Horizontal Diagnostics (New)
    double* rmsx_e;
    double* rmsx_p;
    double* emitx_e; // Geometric horizontal emittance
    double* emitx_p;

    // Potentials and Tracers
    double* wcente; 
    double* wcentp; 
    double* ytre;   
    double* ytrp;   

} tests;

tests* create_tests(void);
void destroy_tests(tests* test);
void record_step(tests* test, int step_k, const Beam* beam_e, const Beam* beam_p, double inst_lumi);
void save_tests_to_csv(const tests* test, const char* filename);

// New function to dump all particles
void save_final_phasespace(const Beam* beam, const char* filename);

//function to plot csv file
void plot_emittance_gnuplot(const char* csv_filename);

//function to plot phase space 
void plot_final_phasespaces(const char* csv_filename);

void plot_trajectory_braid(const char* csv_filename);

#endif