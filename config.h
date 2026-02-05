#ifndef CONFIG_H
#define CONFIG_H

//grid and array size parameters

#define nz 50 // number of slice pairs
#define mpp 50000// number of macro particle pairs in each slice
#define mbin 256 //number of bins for field calculation
#define mbin_x 32 //number of bins horizontally

//derived grid parameters

#define nsl (2*nz + 1) // total number of slices
#define nmp (2*mpp) //total number of macro particles per slice
#define nbin (2*mbin) //total number of bins for field calculation
#define nbin_x (2*mbin_x) //total bins in x direction

//parameters for main loop
#define num_steps (2*nz + 1)
#define test_steps (10) // how often to print test outputs

//beam parameters

// beam energyin GeV
static const double ebeam = 250.0;//125.0;//; 

// number of particles in a bunch
static const double nq = 1.2e11;//2.0e10;//1.2e11; //1.0e9;//0; bug testing

//charge asymmetry
static const double chargeaas = 0.0; 

// horizontal beam displacement in units of sigma_x
static const double x_sigma = 0.0; 

// normalized horizontal emmitance
static const double exn = 8.0e-6;//5.0e-6;//8e-6; 

// normalized vertical emmitance
static const double eyn = 8.0e-9;//3.5e-8; //8.0e-9; 

// horizontal beta function at IP
static const double beta_x0 =1.0;// 0.013;//1.0; 

// vertical beta function at IP
static const double beta_y0 = 0.0014;//0.00041;//0.0014; 

// initial s position of the vertical waist
static const double s_y0 = 0.0; 

// initial s position of the horizontal waist 
static const double s_x0 = 0.0;

// initial vertical displacement in units of sigma_y
static const double disp = 0.0;

//RMS bunch length 
static const double sigma_z = 0.002;//0.0003;//0.002; 

//bunch train length in terms of sigma_z
static const double bn = 3.0;

// vertical range of binning in terms of sigma_y0
static const double sigma_ymax = 50.0; //25.0; 

static const double sigma_xmax = 10.0; //5.0;

// collision frequency in Hz
static const double f_col = 3000; //5.0 * 1312.0;

//crab strength 
static const double crab = 0.0;

#endif
