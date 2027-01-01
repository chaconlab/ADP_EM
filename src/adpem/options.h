/*
 * options.h
 *
 * Command line of adpem. parseOptions() sets these variables; the values below
 * marked (*) are also adjusted while the program runs.
 */

#ifndef ADPEM_OPTIONS_H_
#define ADPEM_OPTIONS_H_

#define prog "adpem" // Program name
#define VERSION "2.1" // Version code

#include <limits.h>  // PATH_MAX: size of the name buffers

/// Reads the command line, sets the variables below and prints a summary.
void parseOptions(int argc, char** argv);

extern char file_map[PATH_MAX];   // input em map
extern char file_pdb[PATH_MAX];   // pdb input
extern char *file_pdb_list[10101]; // pdb input list
extern float resolution; // resolution in A
extern float cutoff; // densitiy cutoff experimental map
extern float cutoff2; // densitiy cutoff simulated map
extern int bw; // spherical harmonics order
extern int number_pdbs; // structures in file_pdb_list
extern int Filter_mode;  // 0 no filter 1 Laplacian kernel
extern int Search_mode;  // 0 FFT full 1 radial 2 mask 3 FFT mask 4 full
extern float Tsampling;  // translational sampling grid units (*)
extern int nsolutions;  // solutions saved (*)
extern float dist_cut_rot; // duplicates: rotational threshold, in units of 180/bw, then degrees (*)
extern float dist_cut_trans; // duplicates: translational threshold, grid units
extern int npeaks_point;        //  max number peaks stored per rotation
extern int npeaks_total;       //  max number peaks stored
extern int npeaks_total_e;       // number of peaks explored
extern int npeaks_total_global; //  max number peaks stored for multiple dockings
extern bool triFile;
extern bool dddFile;
extern bool refFile;
extern char file_tri[PATH_MAX]; // input em tris
extern char file_wis[PATH_MAX]; // input em wis
extern char file_ddd[PATH_MAX]; // input fftw plans
extern char file_ref[PATH_MAX];
extern float rho_width; // width of the spherical layers
extern bool DBUG;
extern bool pdb_option; // fit structures (=true) or a second map (=false)
extern bool wisFile;
extern bool save_files;
extern bool chimera; // True to enable Chimera specific output
extern bool chimbin; // Chimera binary (=true) or plain-text (=false) output.
extern char base_name[PATH_MAX]; // Output files basename
extern bool backbone;
extern bool Nopt;    // switch to turn on off-lattice interpolation
extern bool BFW;    // switch to use weighted BF
extern bool goFast; // switch to interpolate
extern int gaussian_mode; // 0 gaussian 1 kernel
extern float sigma_factor;
extern int Pad_Laplacian;

#endif
