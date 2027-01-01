/*
 * options.cpp
 *
 * Command line of adpem.
 */

#include <iostream>
#include <stdlib.h>
#include <string.h>

#include <cli/CmdLine.h>

#include "options.h"

int pdb_strcasecmp(const char *s1, const char *s2);

// input variables
using namespace std;
using namespace TCLAP;
char file_map[PATH_MAX];   // input em map
char file_pdb[PATH_MAX];   // pdb input
char *file_pdb_list[10101]; // pdb input list
float resolution={16.0}; // resolution in A
float cutoff={0.0}; // densitiy cutoff experimental map
float cutoff2={1E-12}; // densitiy cutoff simulated map
int bw={16}; // spherical harmonics order
int  number_pdbs=1;
int Filter_mode = {1};  // 0 no filter 1 Ft laplacian 2 kernel lapacian
int Search_mode = {1};  // 0 full 1 limited 2 mask
float Tsampling = {2};  // translational sampling grid units
int nsolutions = {100};  // solutions saved
float dist_cut_rot = { 1.5 };
float dist_cut_trans = { 1.5 };
int npeaks_point ={ 5 };        //  max number peaks stored per rotation
int npeaks_total ={ 100 };       //  max number peaks stored
int npeaks_total_e ={ 30 };       // number of peaks explored
int npeaks_total_global ={ 100 }; //  max number peaks stored for multiple dockings
bool triFile =false;
bool dddFile =false;
bool refFile =false;
char file_tri[PATH_MAX]; // input em tris
char file_wis[PATH_MAX]; // input em wis
char file_ddd[PATH_MAX]; // input fftw plans
char file_ref[PATH_MAX];
float rho_width={1};
bool DBUG = false;
bool pdb_option=false;
bool wisFile =false;
bool save_files=true;
bool chimera; // True to enable Chimera specific output
bool chimbin = true; // Chimera binary (=true) or plain-text (=false) output.
char base_name[PATH_MAX]; // Output files basename
bool backbone =false;
bool Nopt=true;    // switch to turn on off-lattice interpolation
bool BFW=true;    // switch to use weighted BF
bool goFast=true; // switch to interpolate
// maybe it can be include for very extpert
int gaussian_mode = { 1 }; // 0 gaussian 1 kernel
float sigma_factor = 3;
int Pad_Laplacian = { 1 };


// True when the input name has a volume extension (.ccp4, .sit, .map, .mrc).
static bool hasVolumeExtension(const char *name)
{
	const char *point=strrchr(name,'.');
	if(point==NULL)
		return false;

	return pdb_strcasecmp(point,".ccp4")==0 || pdb_strcasecmp(point,".sit")==0
		|| pdb_strcasecmp(point,".map")==0 || pdb_strcasecmp(point,".mrc")==0;
}

// Copies a name given on the command line. A name that does not fit is an error: it is never truncated.
static void copyName(char *dst, size_t size, const string &name, const char *option)
{
	if (name.size() >= size)
	{
		fprintf(stderr, "\n  Error-> the name given to %s is longer than %lu characters\n\n", option, (unsigned long)(size-1));
		exit(1);
	}
	strcpy(dst, name.c_str());
}

// Options that cannot be used when the input is a volume (map fitting).
static void checkVolumeOptions(bool multi_set, bool ne_set, bool ref_set)
{
	if(multi_set)
	{
		fprintf(stderr, "\n  Error-> -m option cannot be employed with Map Fitting\n\n");
		exit(1);
	}
	if(ne_set)
	{
		fprintf(stderr, "\n  Error-> --ne option cannot be employed with Map Fitting\n\n");
		exit(1);
	}
	if(ref_set)
	{
		fprintf(stderr, "\n  Error-> -R option cannot be employed with Map Fitting\n\n");
		exit(1);
	}
}

// Sets pdb_option from the extension of file_pdb (structure fitting when it is not a volume).
static void setInputType(bool multi_set, bool ne_set, bool ref_set)
{
	if(hasVolumeExtension(file_pdb))
	{
		// PABLO

		pdb_option=false;
		checkVolumeOptions(multi_set, ne_set, ref_set);
	}
	else
	{
		pdb_option=true;
	}
}

// Reads the structure names listed in a -m file; each one must be readable.
static void readPdbList(const char *list_name)
{
	FILE *pdb_list;
	FILE *fchk;
	char *pdb_name; // allocated by fscanf, as long as the name

	if ( (pdb_list=fopen(list_name, "rt"))==NULL)
	{
		fprintf(stderr, "\n  Error->Cannot open file '%s'\n\n", list_name);
		exit(1);
	}
	number_pdbs=0;
	while(1==fscanf(pdb_list,"%ms",&pdb_name))
	{
		file_pdb_list [number_pdbs] = pdb_name;

		if ( (fchk=fopen(file_pdb_list[number_pdbs], "rt"))==NULL) {
			fprintf(stderr, "\n  Error->No valid pdb files in multiple file '%s'\n\n", list_name);
			exit(1);
		}
		fclose(fchk);

		number_pdbs++;
		if (number_pdbs>10100) {
			fprintf(stderr, "\n  Warning->only 10100 will be docked\n\n");
			break;
		}
	}
	fclose(pdb_list);
}

// Sets the input structures: the file itself, or every structure listed in it (-m).
static void readPdbInputs(bool multi_set)
{
	if (!multi_set)     // only one PDB as input
	{
		number_pdbs=1;
		file_pdb_list[0] = strdup(file_pdb);
	}
	else
	{
		readPdbList(file_pdb);
	}
}

// -R is only used for a single structure; with -m it is ignored with a warning.
static void setReferenceFile(ValueArg<string> &fref, bool multi_set)
{
	if(multi_set)
		fprintf(stdout, "\nWarning:  -R option cannot be employed with multiple PDBs\n");
	else
	{
		copyName(file_ref, sizeof(file_ref), fref.getValue(), "-R");
		refFile = true;
	}
}

// Clamps the peak counts against each other. Call after npeaks_* and nsolutions are read.
static void limitPeakCounts(bool multi_set)
{
	if(npeaks_total>npeaks_total_global)
		npeaks_total=npeaks_total_global;
	npeaks_total_global++;

	if (nsolutions>npeaks_total)
		nsolutions=npeaks_total;
	if (multi_set)
		if (nsolutions>npeaks_total_global)
			nsolutions=npeaks_total_global;

	if (multi_set)
	{
		if (npeaks_total_e < 0) npeaks_total_e=30;
	} else {
		if (npeaks_total_e < 0) npeaks_total_e=nsolutions*2;
	}
}

// Screen summary of the run settings.
static void printRunSummary(bool multi_set)
{
	fprintf( stdout, "%s>\n%s>           ADP_EM\n%s>\n",prog,prog,prog);
	if(pdb_option)
	{
		if (!multi_set)
			fprintf( stdout, "%s>           Single PDB\n",prog);
		else fprintf( stdout, "%s>           Multiple PDBs (%d files) \n",prog, number_pdbs);
	}
	else
	{
		fprintf( stdout, "%s>           EM map\n",prog);
	}
	switch ( Filter_mode )
	{
	case 0: fprintf( stdout, "%s>           No Filtering (cross-correlation)\n",prog ); break;
	case 1: fprintf( stdout, "%s>           Laplacian FT Filtering\n",prog ); break;
	case 2: fprintf( stdout, "%s>           Laplacian Kernel Filtering\n",prog ); break;
	}


	switch ( Search_mode )
	{
	case 0: fprintf( stdout, "%s>           Search Mode: Full (FFT)\n" ,prog); break;
	case 1: fprintf( stdout, "%s>           Search Mode: Radial\n" ,prog); break;
	case 2: fprintf( stdout, "%s>           Search Mode: Mask\n",prog ); break;
	case 3: fprintf( stdout, "%s>           Search Mode: Mask FFT\n",prog ); break;
	case 4: fprintf( stdout, "%s>           Search Mode: Full \n" ,prog); break;

	}

	fprintf( stdout, "%s>           Save %d best fits\n",prog,nsolutions);
	fprintf( stdout, "%s>           Output basename: %s\n",prog, base_name);
}


void parseOptions(int argc, char** argv)
{
	chacon::CmdLine cmd(prog,"SH-based rigid-body exhaustive 6D fitting tool", VERSION );

	try {

		//
		// Define required arguments no labeled
		//

		UnlabeledValueArg<string> map("map","EM density map", true, "default","em map");
		cmd.add( map );

		UnlabeledValueArg<string> pdb("pdb/map/list","Depending of the extension:\n\t .pdb,.mol2: Fitting of an atomic structure PDB: input pdb file.\n\t.mrc.ccp4,.sit: Fitting among volumes: Second volume filename.\n\tWhen multiple option is set (-m): it must be a text file containing all the pdb file names.", true, "default","pdb/map/list");
		cmd.add( pdb );

		UnlabeledValueArg<int> bwsh("bw","Spherical harmonics bandwidth", true, 16,"bw");
		cmd.add( bwsh );

		UnlabeledValueArg<float> cutoff_map("cutoff","EM density cutoff for the first volume", true, 0.0,"cutoff");
		cmd.add( cutoff_map );

		UnlabeledValueArg<float> res("res/cutoff","Depending of type of fitting:\n\tStructure fitting: Resolution in projection of atomic structure.\n\tVolume fitting: Cutoff of the second map.\n", true, 15,"resolution/cutoff");
		cmd.add( res );

		//
		// Define labeled arguments
		//

		SwitchArg Chimera("C","chimera", "Enables specific output for UCSF Chimera integration and disables other output files", true);
		cmd.add( Chimera );

		ValueArg<string> fwis("W","file_wisdom", "FFTW wisdom input file",false,"","string");
		cmd.add( fwis );

		ValueArg<string> fddd("D","file_ddd", "DDD pre-calculated matrix",false,"","string");
		cmd.add( fddd );

		ValueArg<string> ftri("T","file_tri","Trig pre-calculated matrix",false, "","string");
		cmd.add( ftri );

		SwitchArg backb("b","backbone", "Consider only backbone N,CA,C,O,CB", false);
		cmd.add( backb );

		SwitchArg opt("","off", "Disable off-latice optimization", true);
		cmd.add( opt );

		ValueArg<float> layerWidth("","lw", "width between spherical layers (default 1.0)", false,1.0,"float");
		cmd.add( layerWidth );

		ValueArg<float> rcut("","rc", "Rotational threshold to remove duplicates in degrees [factor x 180/bw] (default 2.0)", false, 2.0,"float");
		cmd.add( rcut );

		ValueArg<float> tcut("","rt", "Translational threshold factor in grid units [factor x voxel size] (default 3.0)", false, 3.0,"float");
		cmd.add( tcut );

		ValueArg<int> np_total("","nr","Max number peaks stored in the search (default 100)", false, 100, "int");
		cmd.add( np_total );

		ValueArg<int> np_total_global("","nrm","Max number peaks stored in the multi docking search (default 500)", false, 500, "int");
		cmd.add( np_total_global );

		ValueArg<int> np_rot("","np","Number peaks stored per rotational point (default 3)", false, 3, "int");
		cmd.add( np_rot );

		ValueArg<float> tsampling("t","tsampling", "Translational sampling factor for searching (default 2xVoxel or <3A)", false,-999,"float");
		cmd.add( tsampling );

		ValueArg<int> smode("s","search","0 FFT full | 1 Radial | 2 Mask | 3 FFT mask (default) | 4 Full ", false, 2,"int");
		cmd.add( smode );

		ValueArg<int> nsol("n","nsave","number of solutions saved (default 20)", false, 20, "int");
		cmd.add( nsol);

		ValueArg<int> filter("f","filter","0 none (cross-correlation) or 1 Lapacian filter. By default, "
				"cross-correlation if resolution is better than 15 A or Laplacian filter otherwise.", false, 0,"int");
		cmd.add( filter );

		SwitchArg multi("m","multiple", "Multiple PDB input", true);
		cmd.add( multi );

		SwitchArg no_save("","no_save", "do not save files", true);
		cmd.add( no_save );

		SwitchArg go_fast("","fast", "Intepolate maps according to resolution", true);
		cmd.add( go_fast );

		ValueArg<int> np_total_e("","ne","Number peaks explored per docking (-m) (default 30)", false, -1, "int");
		cmd.add( np_total_e );

		ValueArg<string> fref("R","file_reference", "Reference file to compute rmsd",false,"","string");
		cmd.add( fref );

		ValueArg<float> cutoff_map2("","cutoff2","Cut off of simulated map (default 0)", false, 1E-12, "float");
		cmd.add( cutoff_map2 );

		ValueArg<std::string> Name("o","name", "Output files basename. (default=adpEM)",false,"adpEM","string");
		cmd.add( Name );

		SwitchArg bfw("","noBFW", "disable form factor weights", true);
		cmd.add( bfw );

		// Parse the command line.
		cmd.parse(argc,argv);

		if (bfw.isSet())
		{ BFW = false; }
		else BFW = true;

		if (go_fast.isSet())
		{ goFast = true; }
		else goFast = false;

		// Set variables

		copyName(file_map, sizeof(file_map), map.getValue(), "the EM map");
		copyName(file_pdb, sizeof(file_pdb), pdb.getValue(), "the pdb/map input");

		setInputType(multi.isSet(), np_total_e.isSet(), fref.isSet());

		if (no_save.isSet())
		{
			save_files=false;
		}
		readPdbInputs(multi.isSet());

		if (opt.isSet())
		{ Nopt = false; }
		else Nopt = true;

		cutoff = cutoff_map.getValue();
		resolution = res.getValue();

		bw = bwsh.getValue();

		Tsampling     = tsampling.getValue();
		dist_cut_rot   = rcut.getValue();

		if (backb.isSet())   backbone = true;
		else backbone = false;


		if(filter.isSet()) {
			Filter_mode   = filter.getValue();
			// 2 (kernel Laplacian) is not implemented: the search would use a backup that is never set.
			if (Filter_mode!=0 && Filter_mode!=1)
			{
				fprintf(stderr, "\n  Error-> -f accepts 0 (no filter) or 1 (Laplacian), not %d\n\n", Filter_mode);
				exit(1);
			}
		}
		else {
			if(resolution<14) // if better than 14 A
				Filter_mode = 0; // standard cross-correlation
			else
				Filter_mode = 1; // Laplacian filter
		}

		Search_mode   = smode.getValue();

		dist_cut_trans   = tcut.getValue();
		npeaks_point    = np_rot.getValue();
		npeaks_total    = np_total.getValue();
		npeaks_total_global = np_total_global.getValue();
		nsolutions      = nsol.getValue();
		rho_width       = layerWidth.getValue();
		npeaks_total_e    = np_total_e.getValue();
		limitPeakCounts(multi.isSet());

		if (ftri.isSet())
		{
			copyName(file_tri, sizeof(file_tri), ftri.getValue(), "-T");
			triFile = true;
		}
		if (fddd.isSet())
		{
			copyName(file_ddd, sizeof(file_ddd), fddd.getValue(), "-D");
			dddFile = true;
		}
		if (fwis.isSet())
		{
			copyName(file_wis, sizeof(file_wis), fwis.getValue(), "-W");
			wisFile = true;
		}
		if (fref.isSet())
		{
			setReferenceFile(fref, multi.isSet());
		}

		copyName(base_name, sizeof(base_name), Name.getValue(), "-o"); // Gets Output Basename

		cutoff2 = cutoff_map2.getValue();
		if(!pdb_option)
			Nopt = false; // Optimization not implemented yet with maps

		// Screen output
		printRunSummary(multi.isSet());

		chimera = Chimera.isSet(); // True to enable Chimera specific output

	} catch ( ArgException& e )
	{ cout << "  Error->" << e.error() << " " << e.argId() << endl; }




}
