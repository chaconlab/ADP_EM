/*
 * adpem.cpp
 *
 * SH-based rigid-body exhaustive 6D fitting of atomic structures, or of a second
 * map, into an EM map. The steps are the methods of Fitting (fitting.h):
 *
 *   options.cpp  command line
 *   maps.cpp     input maps and structures, filters
 *   search.cpp   harmonics and exhaustive search
 *   refine.cpp   off-lattice refinement, removal of duplicates
 *   output.cpp   saving the solutions
 */

#include "fitting.h"

// adpem: parses the options and runs the fitting (Fitting::run).
int main(int argc, char *argv[])
{
	Fitting fit; // starts the clock

	parseOptions(argc,argv);
	init_aminoacids(Rosseta,pdb);
	fit.run();
}


// Whole ADP_EM run: harmonics and solution tables, maps, low-resolution preparation, then the
// search for each PDB (or map) and the output of the solutions.
void Fitting::run()
{
	is_multiPDB = number_pdbs>1;

	init_harmonics();
	init_solutions();

	fprintf( stdout, "%s>\n%s>\n",prog,prog);
	read_maps();
	prepare_low();

	if (is_multiPDB)
	{
		fprintf( stdout, "%s>\n%s> Step 2: Search...\n%s>\n", prog,prog,prog );

		if ( (mlog=fopen("adpem_multi.log", "w"))==NULL)
		{
			fprintf(stdout, "%s\n  Error->Cannot open file mlog\n\n",prog);
			exit(1);
		}
	}

	t_search.restart();
	t_search_long.restart();

	for (npdb=0; npdb<number_pdbs; npdb++)
	{
		if (npdb>0)
		{
			clear_solutions();
			restore_low();
		}

		prepare_high();
		project_high();
		search();
		if (Nopt)
			refine();
		remove_duplicates();
		if (Search_mode==2)
			delete mask;
		store_solutions();
		if (is_multiPDB) // a single structure is still needed to save the solutions
		{
			delete_selection(molbb); // shares the atoms of mol
			molbb = NULL;
			delete mol;
			mol = NULL;
		}
	}

	if (is_multiPDB)
	{
		fclose(mlog);
		npeaks=npeaks_global;
	}
	if (nsolutions>npeaks)
		nsolutions=npeaks;

	if (t_search_long.elapsed()<3000.00)
		fprintf( stdout, "%s>\n%s>       Total searching time  %s\n%s>\n%s>\n",prog,prog,  t_search.print_time_sec(), prog,prog );
	else
		fprintf( stdout, "%s> \n%s>      Total searching time  %s\n%s>\n%s>\n",prog,prog,  t_search_long.print_time_sec(), prog,prog );

	save_solutions();

	if (t_total_long.elapsed()<2000.00)
		fprintf( stdout, "%s>         Total Time  %s\n%s>\n%s>\n", prog, t_total.print_time_sec(),prog,prog );
	else
		fprintf( stdout, "%s>         Total Time  %s\n%s>\n%s>\n", prog, t_total_long.print_time_sec(),prog,prog );
}


void Fitting::init_solutions()
{
	for ( int i = 0; i < 10; i++ )
		corr_max2[i] = ( float * ) calloc( npeaks_total, sizeof( float ) );

	for ( int i = 0; i < 7; i++ )
		corr[i] = ( float * ) malloc( sizeof( float ) * npeaks_point );

	if (is_multiPDB)
	{
		for ( int i = 0; i < 10; i++ )
			corr_max_total[i] = ( float * ) calloc( npeaks_total_global, sizeof( float ) );
		corr_names=(char**)malloc(sizeof(char*)*npeaks_total_global);
		for( int i=0;i<npeaks_total_global;i++)
			corr_names[i]=(char*)malloc(sizeof(char)*50);
		centers=(Tcoor*)malloc(sizeof(Tcoor)*npeaks_total_global);
	}
}


void Fitting::clear_solutions()
{
	for ( int i = 0; i < 10; i++ )
		memset( corr_max2[i], 0, sizeof( float ) * npeaks_total );
}


// Multiple fitting: logs the solutions of this structure and merges them into the
// list shared by all.
void Fitting::store_solutions()
{
	if (is_multiPDB)
	{
		for ( int i = 0; i < std::min( 10, npeaks_total ); i++ )
			fprintf( mlog, "%3d %7.2f(%3d) %7.2f(%3d) %7.2f(%3d)  %6.2f %6.2f %6.2f   %6.3f  %s\n", i + 1,
					corr_max2[1] [i] * 180 / M_PI, ( int )corr_max2[7] [i], corr_max2[2] [i] * 180 / M_PI, ( int )corr_max2[8] [i],
					corr_max2[3] [i] * 180 / M_PI, ( int )corr_max2[9] [i], corr_max2[4] [i], corr_max2[5] [i],
					corr_max2[6] [i], corr_max2[0] [i], file_pdb_list[npdb] );

		npeaks_global=select_best_solutions(corr_max2,npeaks,file_pdb_list[npdb], corr_max_total,corr_names,centers,
				mov2,npeaks_global, npeaks_total_global);
		fprintf( stdout, "%s>           Peaks found %d (stored %d (max %d) time: %s\n", prog,npeaks,  npeaks_global, npeaks2, t_search_core.print_time_sec() );
	}
	else
		fprintf( stdout, "%s>           Peaks found %d (from %d peaks) time: %s\n", prog, npeaks, npeaks2, t_search_core.print_time_sec() );
}
