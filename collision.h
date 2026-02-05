#ifndef COLLISION_H
#define COLLISION_H

#include "beam.h"
#include "config.h"

/**
 * @brief bins particles of a slice into 1-D histogram
 * fills b->bins 
 * @param b                 pointer to the beam
 * @param slice_index       index (0 to NSL-1) of the slice to bin
 * @param y_max             vertical range of histogram
 * @param bin_size_y        vertical bin width
 * @param x_max             horizontal range of histogram
 * @param bin_size_x        horizontal bin width 
*/
int bin_slice_particles_2D(Beam* b, int slice_index, double y_max, double bin_size_y, double x_max, double bin_size_x);

/**
 * @brief calculates 1-D field/potential for a slice
 * fills b->field_potential and b->field_gradient 
 * @param b                 pointer to the beam
 * @param bin_size_y        vertical width of a bin
 * @param bin_size_x        horizontal bin width 
 * @param scaled_charge     scaled kick strength for the slice
*/
void calculate_slice_field_2D(Beam* b, double bin_size_x, double bin_size_y);

/**
 * @brief applies kick from source beam to target beam
 * @param target_beam       pointer to target beam
 * @param target_slice_index index of slice in target beam to be kicked
 * @param source_beam       pointer to source beam
 * @param y_max             range of histogram
 * @param bin_size          width of a bin 
 * @param x_max             horizontal range of histogram
 * @param bin_size_x        horizontal bin width      
*/
void apply_kick_to_slice_2D(Beam* target_beam, int target_slice_index, const Beam* source_beam, double y_max, 
double bin_size_y, double x_max, double bin_size_x);

/**
 * @brief drifts particles in beam forward by ds
 * @param b                 pointer to beam to drift
 * @param ds                step length to move forward (dz/2)
*/
void drift_beam_2D(Beam* b, double ds);

/**
 * @brief calculate luminosity 
 * @param beam_e            pointer to electron beam
 * @param beam_p            pointer to positron beam
 * @return                  instantaneous luminosity 
*/
double calculate_slice_luminosity(const Beam* beam_e, const Beam* beam_p);

/**
 * @brief calculate RMS vertical size of a slice
 * @param b                 pointer to beam
 * @param slice_index       index of slice to be calculated
 * @return                  RMS vertical size of beam
*/
double calculate_slice_rms_size(const Beam* b, int slice_index);

/**
 * @brief calculates centroid (mean y position) of a slice
 *
 * @param b                 pointer to the beam to measure
 * @param slice_index       index of slice to be calculated
 * @return                  mean y position of the particle distribution
 */
double calculate_centroid(const Beam* b, int slice_index);

void calculate_slice_moments(const Beam* b, int slice_idx, double* mean_x, double* sig_x, double* mean_y, double* sig_y);
double calculate_luminosity_gaussian(double N1, double N2, 
                                   double sx1, double sy1, double mx1, double my1,
                                   double sx2, double sy2, double mx2, double my2);

void apply_kick_BE(Beam* target, int t_idx, 
                   double N_source, double sig_x_s, double sig_y_s, 
                   double mean_x_s, double mean_y_s, double gamma);

#endif