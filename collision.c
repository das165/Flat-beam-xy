/* #include "beam.h"
#include "config.h"
#include "collision.h"
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <fftw3.h>
#include <complex.h>

static double complex w_faddeeva(double complex z) {
    double x = creal(z);
    double y = cimag(z);
    double complex val;


}

int bin_slice_particles_2D(Beam* b, int slice_index, double y_max, double bin_size_y, double x_max, double bin_size_x) {
    if (b==NULL) return 0;

    const int N_total = nbin * nbin_x;
    //clear bins
    memset(b->bins_2d, 0 ,N_total * sizeof(int));

    //find starting position of slice 
    double* y_slice = b->y + (slice_index * nmp);
    double* x_slice = b->x + (slice_index * nmp);

    //density factor (calculated in main.c)
    double density_factor = b->q_slice[slice_index];

    //loop over all particles in this slice
    // now using Cloud in Cell (CIC) instead of Nearest Grid Point (NGP)  
    for (int j  = 0; j < nmp; j++) {

        // find poisitoin and fractional distance:

        // bin point normalized to grid (0 to nbin/nbin_x)
        double y_norm = (int)floor((y_slice[j] + y_max )/ bin_size_y);
        double x_norm = (int)floor((x_slice[j] + x_max )/ bin_size_x);

        // find integer index of lower left node
        int iy = (int)floor(y_norm);
        int ix = (int)floor(x_norm);

        // find fractional dist. into bin
        double dy_frac = y_norm - iy;
        double dx_frac = x_norm - ix;

        // calculate weights for each neighboring node: 
        double w_x_lo = 1.0 - dx_frac;
        double w_x_hi = dx_frac;
        double w_y_lo = 1.0 - dy_frac;
        double w_y_hi = dy_frac;

        // single macroparticle weight always 1
        //distribute charge:
        
        //node (ix,iy)
        if (ix >= 0 && ix < nbin_x && iy >=0 && iy < nbin) {
            int index_1D = iy * nbin_x + ix;
            b->bins_2d[index_1D] += w_x_lo * w_y_lo * density_factor;
        }
        //node (ix+1,iy)
        if (ix + 1 >= 0 && ix + 1 < nbin_x && iy >=0 && iy < nbin) {
            int index_1D = iy * nbin_x + ix + 1;
            b->bins_2d[index_1D] += w_x_hi * w_y_lo * density_factor;
        }
        //node (ix+1,iy+1)
        if (ix + 1 >= 0 && ix + 1 < nbin_x && iy + 1 >=0 && iy + 1< nbin) {
            int index_1D = (iy + 1) * nbin_x + ix + 1;
            b->bins_2d[index_1D] += w_x_hi * w_y_hi * density_factor;
        }
        //node (ix,iy+1)
        if (ix >= 0 && ix < nbin_x && iy + 1 >=0 && iy + 1 < nbin) {
            int index_1D = (iy + 1) * nbin_x + ix + 1;
            b->bins_2d[index_1D] += w_x_lo * w_y_hi * density_factor;
        }
    }
    // In CIC every particle contributes to charge so binned_particle_count is just nmp
    return nmp;
}


void calculate_slice_field_2D(Beam* b, double bin_size_x, double bin_size_y) {
    if (b==NULL) return;

    // need to use a 2-D poisson solver now to calculate field and potential instead of the simple 1-D summation
    // using fft poisson solver

    int nx = nbin_x; // rows 
    int ny = nbin; // columns
    int total = nx * ny;

    //allocate fftw arrays 
    fftw_complex* in = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * total);
    fftw_complex* out = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * total);

    //input density (real -> complex)
    for(int i=0; i<total; i++) {
        // Real part is density, Imag part is 0
        in[i][0] = b->bins_2d[i]; 
        in[i][1] = 0.0;
    }
    
    //forward 2d fft 
    fftw_plan p_fwd = fftw_plan_dft_2d(ny,nx,in,out,FFTW_FORWARD,FFTW_ESTIMATE);
    fftw_execute(p_fwd);

    //solve poisson eqn in k-space
    //V_k = rho_k / k^2

    double Lx = nx * bin_size_x;
    double Ly = ny * bin_size_y;
    double kx_base = 2.0 * M_PI / Lx;
    double ky_base = 2.0 * M_PI / Ly;

    double r_smooth = 1.5 * bin_size_y;
     
    for (int y=0; y<ny; y++ ) {
        // handle nyquist frequencies:
        double ky = (y <= ny/2) ? y * ky_base : (y - ny) * ky_base;

        for (int x=0; x<nx; x++) {
            double kx = (x <= nx/2) ? x * kx_base : (x-nx) * kx_base;
            double k2 = kx*kx + ky*ky;

            int index = y*nx + x;

            if (k2 > 1e-9) {
                double filter = exp(-k2 * r_smooth * r_smooth / 2.0); 
                out[index][0] = (out[index][0] / k2) * filter;
                out[index][1] = (out[index][1] / k2) * filter;
                //out[index][0] /= k2;
                //out[index][1] /= k2;
            } else { 
                //zero out dc component
                out[index][0] = 0;
                out[index][1] = 0;
            }
        }
    }

    //inverse fft back to real space 
    fftw_plan p_inv = fftw_plan_dft_2d(ny,nx,out,in,FFTW_BACKWARD,FFTW_ESTIMATE);
    fftw_execute(p_inv);

    //normalzie and convert to real and add back to potential vector:
    double norm = 1.0 / total;
    for (int i=0; i<total; i++) {
        b->potential_2d[i] = in[i][0] * norm;
    }

    fftw_destroy_plan(p_fwd);
    fftw_destroy_plan(p_inv);
    fftw_free(in);
    fftw_free(out);

    //calculate E -fields (finite difference)
    for (int y=0; y<ny; y++) {
        for (int x=0; x<nx; x++) {
            int index = y*nx + x;

            // periodic indices
            int x_prev = (x - 1 + nx) % nx;
            int x_next = (x + 1) % nx;
            int y_prev = (y - 1 + ny) % ny;
            int y_next = (y + 1) % ny;
            
            // store potentials for finite difference
            double v_xp = b->potential_2d[y*nx + x_next];
            double v_xm = b->potential_2d[y*nx + x_prev];
            double v_yp = b->potential_2d[y_next*nx + x];
            double v_ym = b->potential_2d[y_prev*nx + x];
            
            // calculate field
            b->gradient_x_2d[index] = -(v_xp - v_xm) / (2.0 * bin_size_x);
            b->gradient_y_2d[index] = -(v_yp - v_ym) / (2.0 * bin_size_y);
        }
    }

}


void apply_kick_to_slice_2D(Beam* t_beam, int t_index, const Beam* s_beam, double y_max, 
double bin_size_y, double x_max, double bin_size_x) {
    if (t_beam==NULL || s_beam==NULL) return;

    // get pointers to target slice particles
    double* t_y = t_beam->y + t_index*nmp;
    double* t_py = t_beam->py + t_index*nmp;

    double* t_x = t_beam->x + t_index*nmp;
    double* t_px = t_beam->px + t_index*nmp;

    // loop over each macro particle
    for (int j=0; j<nmp; j++) {
        //get normalized coordinates on the grid
        double gx = (t_x[j] + x_max) / bin_size_x; 
        double gy = (t_y[j] + y_max) / bin_size_y;
        // bottom left corner of cell containing particle 
        int ix = (int)floor(gx);
        int iy = (int)floor(gy);
        //fractional distance
        double fx = gx - ix;
        double fy = gy - iy;

        if (ix >= 0 && ix < nbin_x-1 && iy >= 0 && iy < nbin-1) {
            int idx00 = iy * nbin_x + ix;
            int idx10 = iy * nbin_x + (ix + 1);
            int idx01 = (iy + 1) * nbin_x + ix;
            int idx11 = (iy + 1) * nbin_x + (ix + 1);

            double ex_kick = s_beam->gradient_x_2d[idx00]*(1-fx)*(1-fy) +
                                s_beam->gradient_x_2d[idx10]*fx*(1-fy) +
                                s_beam->gradient_x_2d[idx01]*(1-fx)*fy +
                                s_beam->gradient_x_2d[idx11]*fx*fy;

            double ey_kick = s_beam->gradient_y_2d[idx00]*(1-fx)*(1-fy) +
                                s_beam->gradient_y_2d[idx10]*fx*(1-fy) +
                                s_beam->gradient_y_2d[idx01]*(1-fx)*fy +
                                s_beam->gradient_y_2d[idx11]*fx*fy;

            t_px[j] -= ex_kick;
            t_py[j] -= ey_kick;
        }
    }
}


void drift_beam_2D(Beam* b, double ds) {
    if (b==NULL) return;

    int total_particles = nsl*nmp;

    for (int n = 0; n<total_particles; n++) {
        b->y[n] += b->py[n] * ds;
        b->x[n] += b->px[n] * ds;
    }
}


double calculate_slice_luminosity(const Beam* beam_e, const Beam* beam_p) {
    if (beam_e==NULL || beam_p==NULL) return 0.0;

    double lumi = 0.0;
    int total = nbin*nbin_x;
    //calculate dot product 
    for (int i = 0; i< total; i++) {
        lumi += (double)beam_e->bins_2d[i] * (double)beam_p->bins_2d[i];
    }
    return lumi;
}


double calculate_slice_rms_size(const Beam* b, int slice_index) {
    if (b==NULL) return 0.0;

    double sum_y = 0.0;
    double sum_y_sq = 0.0;

    //find slice position
    double* y_slice = b->y + (slice_index*nmp);


    for (int j = 0; j < nmp; j++) {
        double y_j = y_slice[j];
        sum_y += y_j;
        sum_y_sq += y_j * y_j;
    }

    double n_part = (double)nmp;
    //<y>
    double mean_y = sum_y / n_part;
    //<y^2>
    double mean_y_sq = sum_y_sq / n_part;
    //var = <y^2> - <y>^2
    double variance = mean_y_sq - mean_y * mean_y;
    //handle fperror
    if (variance < 0) {
        return 0.0;
    }
    return sqrt(variance);

}

double calculate_centroid(const Beam* b, int slice_index) {
    if (b == NULL) return 0.0;

    double sum_y = 0.0;
    
    //find slice position
    double* y_slice = b->y + (slice_index*nmp);

    for (int j = 0; j < nmp; j++) {
        sum_y += y_slice[j];
    }

    return sum_y / (double)nmp;
}
*/

#include "beam.h"
#include "config.h"
#include "collision.h"
#include "constants.h" 
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* * Calculates statistical moments (mean, sigma) for a specific slice.
 */
void calculate_slice_moments(const Beam* b, int slice_idx, double* mean_x, double* sig_x, double* mean_y, double* sig_y) {
    if (b == NULL) return;

    double sum_x = 0, sum_sq_x = 0;
    double sum_y = 0, sum_sq_y = 0;
    
    // Pointers to the start of the slice
    double* ptr_x = b->x + (slice_idx * nmp);
    double* ptr_y = b->y + (slice_idx * nmp);

    // Accumulate sums
    for (int i = 0; i < nmp; i++) {
        double x = ptr_x[i];
        double y = ptr_y[i];
        sum_x += x;
        sum_sq_x += x * x;
        sum_y += y;
        sum_sq_y += y * y;
    }

    double N = (double)nmp;
    
    // Calculate Means
    *mean_x = sum_x / N;
    *mean_y = sum_y / N;

    // Calculate Variances
    double var_x = (sum_sq_x / N) - (*mean_x * *mean_x);
    double var_y = (sum_sq_y / N) - (*mean_y * *mean_y);

    // Return RMS sizes 
    *sig_x = (var_x > 0.0) ? sqrt(var_x) : 1e-12;
    *sig_y = (var_y > 0.0) ? sqrt(var_y) : 1e-12;
}

/* * Analytical Gaussian Luminosity formula.
 */
double calculate_luminosity_gaussian(double N1, double N2, 
                                   double sx1, double sy1, double mx1, double my1,
                                   double sx2, double sy2, double mx2, double my2) {
    
    // Combined sigma squares
    double sig_x_sq = sx1*sx1 + sx2*sx2;
    double sig_y_sq = sy1*sy1 + sy2*sy2;

    // Separation of centroids
    double dx = mx1 - mx2;
    double dy = my1 - my2;

    // Pre-factor: f * N1 * N2 / (2 * pi * sig_x_tot * sig_y_tot)
    // Note: f_col and geometric units handled in main.c, this returns raw overlap density
    double norm = 1.0 / (2.0 * M_PI * sqrt(sig_x_sq * sig_y_sq));
    
    // Exponential term due to offset
    double exp_term = exp( -0.5 * (dx*dx/sig_x_sq + dy*dy/sig_y_sq) );

    return N1 * N2 * norm * exp_term;
}

/*
 * Applies the Bassetti-Erskine kick.
 * Uses Flat Beam Approximation (Sigma_x >> Sigma_y), which is 
 * standard for ILC/CLIC parameters. 
 * This is infinite resolution and immune to grid noise.
 */
void apply_kick_BE(Beam* target, int t_idx, 
                   double N_source, double sig_x_s, double sig_y_s, 
                   double mean_x_s, double mean_y_s, double gamma) {
    
    // Kick Strength Factor: 2 * N * re / gamma
    double factor = (2.0 * N_source * re) / gamma;

    // Pointers to target particles
    double* t_x = target->x + (t_idx * nmp);
    double* t_y = target->y + (t_idx * nmp);
    double* t_px = target->px + (t_idx * nmp);
    double* t_py = target->py + (t_idx * nmp);

    // Pre-calculate constants for speed
    double sqrt_pi_2 = sqrt(M_PI / 2.0);
    double inv_sig_x = 1.0 / sig_x_s;
    double inv_sqrt2_sig_y = 1.0 / (sqrt(2.0) * sig_y_s);

    for (int i = 0; i < nmp; i++) {
        // Distance from source centroid
        double dx = t_x[i] - mean_x_s;
        double dy = t_y[i] - mean_y_s;

        // 1. Calculate local charge density scaling based on X position
        // Exp(-x^2 / 2sigx^2)
        double term_x = exp(-0.5 * dx*dx / (sig_x_s * sig_x_s));
        
        // 2. Calculate the Erf field profile for Y
        // Field ~ Erf( y / sqrt(2)sigy )
        double term_y = erf(dy * inv_sqrt2_sig_y);

        // 3. Horizontal Kick (1/x repulsion, modulated by gaussian)
        // For superflat beams, x-kick is usually negligible compared to y-kick, 
        // but we include the first order term.
        double dpx; 
        if (fabs(dx) > 1e-12) {
             dpx = -factor * (1.0 - term_x) / dx;
        } else {
             dpx = 0.0;
        }

        // 4. Vertical Kick (The dominant pinch force)
        // dpy = - (2 N re / gamma) * (sqrt(pi/2) / sig_x) * exp_x * erf_y
        double dpy = -factor * (sqrt_pi_2 * inv_sig_x) * term_x * term_y;

        // Apply
        t_px[i] += dpx;
        t_py[i] += dpy;
    }
}

// Simple drift, unchanged
void drift_beam_2D(Beam* b, double ds) {
    if (b==NULL) return;
    int total_particles = nsl*nmp;
    for (int n = 0; n<total_particles; n++) {
        b->y[n] += b->py[n] * ds;
        b->x[n] += b->px[n] * ds;
    }
}