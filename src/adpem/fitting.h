/*
 * fitting.h
 *
 * State of one run of adpem and the steps that work on it. "Low" is the EM map and
 * "high" the structure, or second map, fitted into it.
 */

#ifndef ADPEM_FITTING_H_
#define ADPEM_FITTING_H_

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <libvolume/include/floatops.h>
#include <libpdb/include/Macromolecule.h>
#include <libfrm/include/Correlation.h>
#include <libtools/include/timer.h>
#include <libadp/include/adp_refine.h>
#include <libadp/include/adp_solutions.h>

#include "options.h"

class Fitting
{
public:
	Fitting();
	~Fitting();                    // releases the maps, structures and solution tables
	void run();

private:
	// maps.cpp
	void read_maps();
	void prepare_low();            // crop, resample and filter the EM map
	void prepare_high();           // the same for the current structure or second map
	void read_structure();         // structure -> map at the given resolution
	void prepare_second_map();
	void report_high();
	void make_mask();              // translations explored by the mask search
	int radius(vlVolume *vol);     // half diagonal, in voxels

	// search.cpp
	void init_harmonics();
	void project_high();           // harmonics of the high map, translation limits
	void search();
	bool correlate_at(float x, float y, float z); // best rotations at one translation
	void sample_low(float x, float y, float z);
	void search_radial();
	float explore_shell(float rho);               // returns its best correlation
	void search_mask();
	void search_full();
	void search_fft();
	vlVolume *centred_high(const vlPoint3f &origin);
	vlVolume *fft_translation_map(const vlPoint3f &origin);
	float full_points();           // translations of a full search

	// refine.cpp
	void refine();
	void refine_setup_map();
	void restore_low();            // undoes refine_setup_map() for the next structure
	void refine_setup_structure();
	void refine_release();         // frees what the two setups above allocated
	void remove_duplicates();

	// adpem.cpp
	void init_solutions();
	void clear_solutions();
	void store_solutions();

	// output.cpp
	void save_solutions();
	void open_chimera();
	void chimera_solution(int i, const Tcoor mov, EulerRot *rot);
	void save_multiple(int i);
	void save_structure(int i);
	void save_map(int i);

	bool is_multiPDB;
	int npdb;                      // current structure

	// low map
	vlVolume *vol_lo;              // filtered, used in the search
	vlVolume *vol_lo_backup;       // before the filter
	vlVolume *vol_lo_backup_nofast;// before the filter and the resampling of --fast
	vlPoint3f origin_lo;
	float cx_lo, cy_lo, cz_lo;     // centre
	int rin_lo[2], rout_lo[2], rzero_lo[2]; // radii: inner, outer, empty
	S_Grid grid;                   // surface of the map, for the mask
	vlVolume *mask;

	// high map
	Macromolecule *mol, *molbb;    // structure and its backbone
	vlVolume *vol_hi;
	vlVolume *vol_hi_backup;       // second map before the filter, padded to a cube
	float cx_hi, cy_hi, cz_hi;
	int rin_hi[2], rout_hi[2], rzero_hi[2];
	float *kernel2;                // low-pass kernel and its side
	int dim_vox;
	Tcoor geometricCenter;
	Tcoor mov2;                    // moves the structure to the origin
	int diff[3];                   // second map: half its size, in A
	vlPoint3f prepos1;             // second map: position for a null translation

	// harmonics
	float *buf_lambda, *buf_theta; // precalculated trigonometric data (-T)
	vlSpherical *sph_hi, *sph_lo;
	int rmax_lo;                   // layers of sph_lo
	int rho_max_hi;                // layers of sph_hi
	float limitmin, limitmax;      // range of distances between centres
	float point;                   // where the radial search starts
	int explored;

	// solutions: see libadp/include/adp_solutions.h for the columns
	float *corr[7];                // at one translation
	float *corr_max2[10];          // of the current structure
	int npeaks2;                   // in corr_max2 after the search
	int npeaks;                    // in corr_max2 without duplicates
	float *corr_max_total[10];     // of all the structures, with their name and mov2
	char **corr_names;
	Tcoor *centers;
	int npeaks_global;

	Macromolecule *mol_ref;        // structure given with -R
	FILE *mlog, *f_chimera;
	Htimer t_total, t_search, t_search_core;
	timer t_total_long, t_search_long;
};

#endif
