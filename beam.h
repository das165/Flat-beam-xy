#ifndef BEAM_H
#define BEAM_H

//Beam data structure: holds all the data for ONE beam 

typedef struct {
    
// per-particle properties: 2-D Array

double* y; // vertical position (replaces ye or yp) (size: nmp * nsl, 1-D array for efficient memory allocation)
double* py; // vertical momentum y' (replaces pye or pyp) "   "   "   "   "
double* x; //horizontal position (size: nmp * nsl)
double* px; //horizontal momentum x' ("    "   ")

//per-slice properties (1D Arrays, size NSL)
//hold the data that is unique to each slice.
    
double* sl_position;    // z-position of each slice 
double* q_slice;        // Charge per slice 
double* sigma_y;        // RMS vertical size per slice 
double* sigma_x;        // RMS horizontal size per slice
double* sigma_py;       // RMS vertical momentum per slice 
double* sigma_px;       // RMS horizontal momentum per slice
double* s0;             // Initial 's' position for propagation per slice
double* beta_y;         // Beta y function per slice
double* beta_x;         // Beta x function per slice
double* s_y;            // Waist position per slice
double* s_x;            // Waist x position per slice

int* bins_2d; //2-D histogram of charge density distribution
double* potential_2d; // 2-D electric potential (replaces we or wp)
double* gradient_x_2d; // 2-D electeric field x 
double* gradient_y_2d; // 2-D electric field y 

} Beam;


/**
 * @brief Allocates all memory for a new Beam struct 
 * @return A pointer to the newly created Beam, or null on failure
*/
Beam* create_beam(void);

/**
 * @brief Frees all memory associated with a beam struct
 * @param b A pointer to the Beam to be destroyed
*/
void destroy_beam(Beam* b);

/**
 * @brief Fills the beam with its initial particle distribution 
 * @param b                     pointer to beam to initialize
 * @param gamma                 lorentz factor  
 * @param epsilon_y             geometrical vertical emittance
 * @param delta_y               intitial vertical displacement
 * @param epsilon_x             geometrical horizontal emittance
 * @param delta_x               inital horizontal displacement 
*/
void initialize_beam_distribution(Beam* b, 
                                double gamma,
                                double epsilon_y,
                                double delta_y,
                                double epsilon_x,
                                double delta_x);
                                

#endif