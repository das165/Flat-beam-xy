#include "beam.h"
#include "config.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

//helper function to allocate 1D array of doubles 
static double* allocate_memory(int size) {
    double* arr = (double*)calloc(size, sizeof(double));
    if (arr==NULL) {
        printf("Error: failed to allocate");
    }
    return arr;
}

Beam* create_beam(void) {

    //allocate memory for the main beam struct itself
    Beam* b = (Beam*)malloc(sizeof(Beam));
    if (b == NULL) {
        printf("Error: failed to allocate memeory for beam struct\n");
        return NULL;
    }

    //allocate memory to the components inside the beam struct
    b->y = allocate_memory(nmp * nsl);
    b->py = allocate_memory(nmp * nsl);
    b->x = allocate_memory(nmp * nsl);
    b->px = allocate_memory(nmp * nsl);

    b->sl_position = allocate_memory(nsl);
    b->q_slice = allocate_memory(nsl);
    b->sigma_y = allocate_memory(nsl);
    b->sigma_x = allocate_memory(nsl);
    b->sigma_py = allocate_memory(nsl);
    b->sigma_px = allocate_memory(nsl);
    b->s0 = allocate_memory(nsl);
    b->beta_y = allocate_memory(nsl);
    b->beta_x = allocate_memory(nsl);
    b->s_y = allocate_memory(nsl);
    b->s_x = allocate_memory(nsl);

    b->bins_2d = (int*)calloc(nbin*nbin_x, sizeof(int));
    b->potential_2d = allocate_memory((nbin*nbin_x));
    b->gradient_x_2d = allocate_memory(nbin*nbin_x);
    b->gradient_y_2d = allocate_memory(nbin*nbin_x);


    //check if any allocation failed
    if (b->y == NULL || b->py == NULL || b->bins_2d == NULL || 
        b->potential_2d == NULL || b->gradient_x_2d == NULL || b->gradient_y_2d == NULL || b->sl_position == NULL || b->q_slice == NULL
        || b->sigma_y == NULL || b->sigma_py == NULL || b->s0 == NULL|| b->beta_y == NULL || b->s_y == NULL) 
    {
        printf("ERROR: failed to allocate memory for beam components\n");
        //free everything allocated so far to prevent a memory leak.
        free(b->y); 
        free(b->py);
        free(b->x);
        free(b->px);
        free(b->bins_2d);
        free(b->potential_2d);
        free(b->gradient_x_2d);
        free(b->gradient_y_2d);
        free(b->beta_y);
        free(b->beta_x);
        free(b->q_slice);
        free(b->s0);
        free(b->s_y);
        free(b->s_x);
        free(b->sl_position);
        free(b->sigma_py);
        free(b->sigma_y);
        free(b->sigma_x);
        free(b->sigma_px);
        free(b); //free the struct itself
        return NULL;
    }

    //return fully allocated struct
    return b;
}


void destroy_beam(Beam* b) {

    //check if already null
    if (b == NULL) {
        return;
    }

    //free internal components
    free(b->bins_2d);
    free(b->potential_2d);
    free(b->gradient_x_2d);
    free(b->gradient_y_2d);
    free(b->py);
    free(b->y);
    free(b->x);
    free(b->px);
    free(b->beta_y);
    free(b->beta_x);
    free(b->q_slice);
    free(b->s0);
    free(b->s_y);
    free(b->s_x);
    free(b->sl_position);
    free(b->sigma_py);
    free(b->sigma_y);
    free(b->sigma_px);
    free(b->sigma_x);

    //free the struct itslef
    free(b);

}


//helper mox-muller function
static void box_muller(double* g1, double* g2){

    double u1 = (double)rand()/ (double)RAND_MAX;
    if (u1 == 0.0) u1 = 1.0e-9;

    double u2 = (double)rand() / (double)RAND_MAX;

    double a = sqrt(-2.0 * log(1.0 - u1));
    double phi = 2.0 * M_PI * (u2 - 0.5);

    *g1 = a * sin(phi);
    *g2 = a * cos(phi);
}

void initialize_beam_distribution(Beam* b, 
                                double gamma,
                                double epsilon_y,
                                double delta_y,
                                double epsilon_x,
                                double delta_x)
{
    //check for pointer validity
    if (b == NULL) {
        printf("Error: cannot inititalize null beam \n");
    }


    //set up slices 
    const double dz = bn * sigma_z / (double)nz; //incremental step in z direction
    
    for (int i = 0; i < nsl; i++) {
        
        int k = i - nz; //runs from -50 to +50

        b->sl_position[i] = -k * dz; //set intial slice position
        b->q_slice[i] = exp(-0.5 * pow(k * dz/ sigma_z, 2.0)); // will get rewritten later

        //Vertical TWISS parameters 
        b->beta_y[i] = beta_y0; // beta_y function for each slice
        b->s_y[i] = s_y0 + crab * b->sl_position[i]; // set waist position for each slice
        b->sigma_y[i] = sqrt(epsilon_y * b->beta_y[i]); // RMS vertical size
        b->sigma_py[i] = sqrt(epsilon_y/ b->beta_y[i]); //RMS vertical momentum 
        
        //Horizontal TWISS parameters
        b->beta_x[i] = beta_x0; // beta_x function for each slice
        b->s_x[i] = s_x0 + crab * b->sl_position[i]; // set horizontal waist pos. for each slice
        b->sigma_x[i] = sqrt(epsilon_x * b->beta_x[i]); // RMS horizontal size
        b->sigma_px[i] = sqrt(epsilon_x/ b->beta_x[i]); // RMS horizontal momentum 

        double sl_first = (double)nz * dz;
        b->s0[i] = b->sl_position[i] - b->s_y[i] - sl_first; // initial s position for propagation for each slice
    
    }

    //generate particles 
    //loop over slices

    for (int i = 0; i < nsl; i++) {
        double s0_i = b->s0[i];
        double sigma_y_i = b->sigma_y[i];
        double sigma_py_i = b->sigma_py[i];

        double sigma_x_i = b->sigma_x[i];
        double sigma_px_i = b->sigma_px[i];

        for (int j = 0; j < nmp; j+=2) { //loop over particle pairs
            double g1,g2;
            box_muller(&g1,&g2); // random pair for y,py assignment

            double g3,g4;
            box_muller(&g3,&g4); // random pair for x,px assignment 

            double pp_x = g4 * sigma_px_i;
            double xx = g3 * sigma_x_i + pp_x * s0_i;

            double pp_y = g2 * sigma_py_i;
            double yy = g1 * sigma_y_i + pp_y * s0_i;

            //get flat 1-D array index for particle (i,j)
            int index1 = i * nmp + j;
            int index2 = i * nmp + j + 1;

            b->py[index1] = pp_y;
            b->y[index1] = yy + delta_y;

            b->px[index1] = pp_x;
            b->x[index1] = xx + delta_x;

            b->py[index2] = -pp_y;            //symmetric sister particle
            b->y[index2] = -yy + delta_y;

            b->px[index2] = -pp_x;
            b->x[index2] = -xx + delta_x; 
        }
    }

    printf("Beam initialization finished \n");

}

