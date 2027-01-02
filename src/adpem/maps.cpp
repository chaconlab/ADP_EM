/*
 * maps.cpp
 *
 * Input maps and structures of adpem: reading, resampling, centring and filtering.
 */

#include "fitting.h"

static const int surf_radius = 10;

Fitting::Fitting()
	: is_multiPDB(false), npdb(0), vol_lo(NULL), vol_lo_backup(NULL), vol_lo_backup_nofast(NULL),
	  grid(NULL), mask(NULL), mol(NULL), molbb(NULL), vol_hi(NULL), vol_hi_backup(NULL),
	  kernel2(NULL), dim_vox(0), buf_lambda(NULL), buf_theta(NULL), sph_hi(NULL), sph_lo(NULL),
	  explored(0), npeaks2(0), npeaks(0), corr_names(NULL), centers(NULL), npeaks_global(0),
	  mol_ref(NULL), mlog(NULL), f_chimera(NULL)
{
	t_total.restart();
	t_total_long.restart();
}


Fitting::~Fitting()
{
	restore_low(); // a multi-structure --fast refinement leaves the resampled maps aside
	delete vol_lo;
	delete vol_lo_backup;
	delete vol_lo_backup_nofast;
	if (grid != NULL)
		destroyGrid(grid);
	delete_selection(molbb); // shares the atoms of mol
	delete mol;
	delete vol_hi;
	delete vol_hi_backup;
	free(kernel2);
	free(buf_lambda);
	free(buf_theta);
	if (sph_lo != sph_hi) // search() makes sph_lo an alias of sph_hi
		delete sph_lo;
	delete sph_hi;
	for ( int i = 0; i < 7; i++ )
		free(corr[i]);
	for ( int i = 0; i < 10; i++ )
		free(corr_max2[i]);
	if (is_multiPDB)
	{
		for ( int i = 0; i < 10; i++ )
			free(corr_max_total[i]);
		for ( int i = 0; i < npeaks_total_global; i++ )
			free(corr_names[i]);
		free(corr_names);
		free(centers);
	}
	delete mol_ref;
}


int Fitting::radius(vlVolume *vol)
{
	return ( int )ceil( sqrt( ( double )( vol->dim().x() * vol->dim().x() + vol->dim().y() * vol->dim().y()
			+ vol->dim().z() * vol->dim().z() ) ) / 2.0 );
}


void Fitting::read_maps()
{
	if (pdb_option)
	{
		fprintf( stdout, "%s> Step 1: Processing EM-map & pdb...\n%s>\n",prog,prog );
		fprintf( stdout, "%s>    3DMAP  %s\n",prog,file_map);
		vol_lo=FOPS::readFile(file_map);
		return;
	}

	fprintf( stdout, "%s> Step 1: Processing EM-map & EM-map...\n%s>\n",prog,prog );
	vol_lo=FOPS::readFile(file_map);
	vol_hi=FOPS::readFile( file_pdb_list[0] );

	// both maps with the finest of the two samplings
	if(vol_hi->units().x()<vol_lo->units().x())
		vol_lo=FOPS::interpolate_map(vol_lo,vol_hi->units(),true); // true: deletes the original map
	else if(vol_hi->units().x()>vol_lo->units().x())
		vol_hi=FOPS::interpolate_map(vol_hi,vol_lo->units(),true);
}


void Fitting::prepare_low()
{
	int bw_initial_sampling = (bw<64) ? 128 : bw;
	int radio_lo;

	if (Tsampling<=0.0)
		Tsampling=2.0; // default 2x voxel size
	if (Search_mode==3)
		Tsampling=1.0;

	fprintf( stdout, "%s>           Resolution %3f cutoff %3f\n",prog,resolution,cutoff);
	fprintf( stdout, "%s>           Initial dimensions %dx%dx%d\n", prog, vol_lo->dim().x(), vol_lo->dim().y(), vol_lo->dim().z());

	FOPS::threshold( vol_lo, cutoff );
	vol_lo=FOPS::crop( vol_lo, 1E-12 ,true);
	vol_lo=FOPS::padVolume( vol_lo, vlDim( 1, 1, 1),true); // room for the Laplacian

	vol_lo->getPosition(&origin_lo);
	vol_lo_backup_nofast=FOPS::padVolume( vol_lo, vlDim( 0,  0,  0 ) ,false);
	vol_lo_backup_nofast->setPosition(origin_lo);

	if (goFast && (vol_lo->units().x()<resolution*0.25) && (vol_lo->units().x()<3.0))
	{
		float new_units= ceil(resolution*0.2*10)/10.0;  // width 1/5 of resolution...
		if (new_units>3.0) new_units=3.0;
		fprintf( stdout, "%s>		    Voxel size %.3fx interpolate to %.3fx\n",prog, vol_lo->units().x(), new_units );
		vol_lo=FOPS::interpolate_map(vol_lo, vlUnit( new_units, new_units,  new_units), true);
		fprintf( stdout, "%s>           New dimensions %dx%dx%d\n", prog, vol_lo->dim().x(), vol_lo->dim().y(), vol_lo->dim().z());
	}

	fprintf( stdout, "%s>		    Grid Size %.3fx%.3fx%.3f\n",prog,
			vol_lo->units().x(), vol_lo->units().y(), vol_lo->units().z() );
	vol_lo->getPosition(&origin_lo);
	fprintf( stdout, "%s>           Origin  %fx%fx%f\n",prog,	origin_lo.x(), origin_lo.y(), origin_lo.z()  );

	// centre of the box, not of masses
	radio_lo = radius( vol_lo );
	cx_lo=vol_lo->dim().x()/2.0-0.5;
	cy_lo=vol_lo->dim().y()/2.0-0.5;
	cz_lo=vol_lo->dim().z()/2.0-0.5;
	delete FOPS::volumetric_sampling_slow( vol_lo, rin_lo, rout_lo, rzero_lo, bw_initial_sampling, radio_lo, cx_lo, cy_lo, cz_lo,rho_width);

	fprintf( stdout, "%s>           Mass center  %.3fx%.3fx%.3f\n", prog,cx_lo, cy_lo, cz_lo );
	fprintf( stdout, "%s>           Shift to center  %.3fx%.3fx%.3f\n",prog,
			(vol_lo->dim().x())/2.0 - 0.5-cx_lo, (vol_lo->dim().y())/2.0 - 0.5-cy_lo, (vol_lo->dim().z())/2.0 - 0.5-cz_lo );
	fprintf( stdout, "%s>           Radii E %2d %2d I %2d %2d Z %2d %2d\n", prog,
			rout_lo[0], rout_lo[1], rin_lo[0], rin_lo[1], rzero_lo[0], rzero_lo[1] );

	if (Search_mode==2) // radii of the mask instead of those of the map
	{
		vlVolume *padded = FOPS::padVolume( vol_lo, vlDim( surf_radius+2,  surf_radius+2,  surf_radius+2 ), false );
		grid=FOPS::surfaceMask_grid( padded,surf_radius);
		mask=FOPS::erode_grid( vol_lo,grid,0,surf_radius);

		delete FOPS::volumetric_sampling_slow( mask, rin_lo, rout_lo, rzero_lo, bw_initial_sampling, radio_lo, cx_lo, cy_lo, cz_lo,rho_width);

		fprintf( stdout, "%s>           Radii E %2d %2d I %2d %2d Z %2d %2d\n", prog,
				rout_lo[0], rout_lo[1], rin_lo[0], rin_lo[1], rzero_lo[0], rzero_lo[1] );

		delete mask;
		delete padded;
	}

	vol_lo->getPosition(&origin_lo);
	if (Filter_mode==0 || Filter_mode==1)
		vol_lo_backup=FOPS::padVolume( vol_lo, vlDim( 0,  0,  0 ) ,false);
	if (DBUG && Filter_mode==0) fprintf( stdout, "%s>           No Filtering\n",prog );
	if (Filter_mode==1)
	{
		if (DBUG) fprintf( stdout, "%s>           Laplacian Kernel Filtering\n",prog );
		vol_lo=FOPS::convoluteK( vol_lo, adp_laplacian, 3 ,true);
		vol_lo=FOPS::padVolume( vol_lo, vlDim( -1,-1,-1),true);
		vol_lo->setPosition(origin_lo);
	}

	fprintf( stdout, "%s>           Mass center  %.3fx%.3fx%.3f\n", prog,cx_lo, cy_lo, cz_lo );
	fprintf( stdout, "%s>           Final dimensions %dx%dx%d  voxels %d\n",prog, vol_lo->dim().x(), vol_lo->dim().y(),
			vol_lo->dim().z() , vol_lo->dim().x() * vol_lo->dim().y() * vol_lo->dim().z() );
	fprintf( stdout, "%s>           Origin %fx%fx%f \n", prog,origin_lo.x(), origin_lo.y(), origin_lo.z() );

	dist_cut_rot*=180.0/bw;

	fprintf( stdout, "%s>           Sampling  -> Rot: %.3fº (bw=%d)  Trans: %.3f voxels (%.2f A) \n", prog, 180.0/bw, bw , Tsampling, Tsampling* vol_lo->units().x());
	fprintf( stdout, "%s>           Thresholds-> Rot: %.3fº (%.2f x 180/bw)  Trans: %.3f A (%.2f x voxel size) \n",prog,
			dist_cut_rot, dist_cut_rot*bw/180 , dist_cut_trans*vol_lo->units().x(), dist_cut_trans );
}


void Fitting::prepare_high()
{
	if (pdb_option)
		read_structure();

	if (cutoff2 >1E-12)
	{
		FOPS::threshold( vol_hi, cutoff2);
		vol_hi=FOPS::crop( vol_hi, 1E-12 ,true);
	}

	if (!pdb_option)
		prepare_second_map();

	int radio_hi = radius( vol_hi );
	if (pdb_option)
		FOPS::center_masses( vol_hi, & cx_hi, & cy_hi, & cz_hi );
	else
	{
		cx_hi=vol_hi->dim().x()/2.0-0.5;
		cy_hi=vol_hi->dim().y()/2.0-0.5;
		cz_hi=vol_hi->dim().z()/2.0-0.5;
	}
	report_high();

	if (DBUG)
		fprintf( stdout, "%s>           Radii %2d %2d \n", prog, radio_hi, radius( vol_lo ) );
	delete FOPS::volumetric_sampling_slow( vol_hi, rin_hi, rout_hi, rzero_hi, (bw<64) ? 128 : bw, radio_hi, cx_hi, cy_hi, cz_hi,rho_width);
	fprintf( stdout, "%s>           RAdii %d %d\n",prog,rout_lo[0],rout_hi[0]);

	if (Search_mode==2)
		make_mask();

	vlPoint3f origin_hi;
	vol_hi->getPosition(&origin_hi);
	switch ( Filter_mode )
	{
	case 0: // standard correlation
		if (DBUG) fprintf( stdout, "%s>           No Filtering\n",prog);
		vol_hi =FOPS::padVolume( vol_hi, vlDim (0,0,0),true );
		break;
	case 1:
		if (DBUG) fprintf( stdout, "%s>           Laplacian Kernel Filtering\n",prog );
		vol_hi = FOPS::convoluteK( vol_hi, adp_laplacian, 3 , true);
		vol_hi=FOPS::padVolume( vol_hi, vlDim( -1,-1,-1),true);
		vol_hi->setPosition(origin_hi);
		fprintf( stdout, "%s>           Mass center HI %.3fx%.3fx%.3f\n", prog, cx_hi, cy_hi, cz_hi );
		break;
	}

	fprintf( stdout, "%s>           Final dimensions %dx%dx%d \n", prog,vol_hi->dim().x(), vol_hi->dim().y(), vol_hi->dim().z() );
	if (DBUG)
		fprintf( stdout, "%s>           Processing input & initialization -> %s\n%s>\n", prog,
				t_total.print_time_sec(), prog );
}


void Fitting::read_structure()
{
	Macromolecule *projected; // all the atoms or only the backbone
	float *bfs;
	vlPoint3f origin_hi;

	delete vol_hi; // map of the previous structure (NULL for the first one)
	vol_hi = NULL;
	mol = new Macromolecule();
	mol->readPDB( file_pdb_list[npdb] );
	mol->deleteHYDS();
	mol->delete_waters();
	mol->geoBox();
	if (backbone)
	{
		Conditions *conds= new Conditions();
		Condition  *cond= new Condition(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
		cond->add(" N  ");
		cond->add(" CA ");
		cond->add(" C  ");
		cond->add(" O  ");
		cond->add(" CB ");
		conds->add(cond);
		molbb = mol->select(conds);
		delete conds; // also deletes cond
		projected = molbb;
	}
	else
		projected = mol;

	if (BFW)
	{
		projected->getPtrAtomPropertyBFS(&bfs);
		vol_hi = projected->fillVolumeBFS( vol_lo->units().x(), bfs);
		free(bfs);
	}
	else
		vol_hi = projected->fillVolumeNE( vol_lo->units().x() );

	mol->geoCenter( geometricCenter );

	// low-pass filter
	vol_hi->getPosition(&origin_hi);
	switch ( gaussian_mode )
	{
	case 0:
		vol_hi = FOPS::padVolume( vol_hi, vlDim( vol_hi->dim().x() / 4, vol_hi->dim().y() / 4, vol_hi->dim().z() / 4 ),true );
		origin_hi.x(origin_hi.x()-vol_hi->dim().x() / 4*vol_hi->units().x());
		origin_hi.y(origin_hi.y()-vol_hi->dim().y() / 4*vol_hi->units().y());
		origin_hi.z(origin_hi.z()-vol_hi->dim().z() / 4*vol_hi->units().z());
		FOPS::GaussFilter( vol_hi, resolution );
		vol_hi->setPosition(origin_hi);
		break;
	case 1:
		if (npdb<1)
			FOPS::compute_kernel_Gaussian( & kernel2, & dim_vox,vol_hi->units().x(), resolution, sigma_factor );
		vol_hi = FOPS::convoluteK( vol_hi, kernel2, dim_vox,true );
		origin_hi.x(origin_hi.x()-(dim_vox-1)/2.0*vol_hi->units().x());
		origin_hi.y(origin_hi.y()-(dim_vox-1)/2.0*vol_hi->units().y());
		origin_hi.z(origin_hi.z()-(dim_vox-1)/2.0*vol_hi->units().z());
		vol_hi->setPosition(origin_hi);
		break;
	}
}


// Crops the second (high-resolution) map, pads it for the Laplacian and copies it into a cube so
// that it can be rotated.
void Fitting::prepare_second_map()
{
	vlPoint3f position;

	vol_hi=FOPS::crop( vol_hi, 1E-12 ,true);
	vol_hi=FOPS::padVolume( vol_hi, vlDim( 1, 1, 1),true); // room for the Laplacian
	vol_hi->getPosition(&position);

	// copy padded to a cube, so that it can be rotated
	int side=0;
	if (vol_hi->dim().x() > side) side=vol_hi->dim().x();
	if (vol_hi->dim().y() > side) side=vol_hi->dim().y();
	if (vol_hi->dim().z() > side) side=vol_hi->dim().z();
	int addx=(side-vol_hi->dim().x())/2;
	int addy=(side-vol_hi->dim().y())/2;
	int addz=(side-vol_hi->dim().z())/2;

	position.x(position.x()-addx*vol_hi->units().x());
	position.y(position.y()-addy*vol_hi->units().y());
	position.z(position.z()-addz*vol_hi->units().z());

	vol_hi_backup=FOPS::padVolume( new vlVolume(vol_hi), vlDim( addx,addy,addz),true);
	vol_hi_backup->setPosition(position);

	cx_hi=vol_hi_backup->dim().x()/2.0;
	cy_hi=vol_hi_backup->dim().y()/2.0;
	cz_hi=vol_hi_backup->dim().z()/2.0;

	diff[0]=  -cx_hi*vol_hi->units().x()+0.5;
	diff[1]=  -cy_hi*vol_hi->units().y()+0.5;
	diff[2]=  -cz_hi*vol_hi->units().z()+0.5;
}


// Prints what is being fitted: the PDB (and its index in a multi-PDB run) or the second map with
// its size and grid.
void Fitting::report_high()
{
	fprintf( stdout, "%s>\n",prog);
	if(pdb_option)
	{
		if (is_multiPDB)
			fprintf( stdout, "%s>    PDB    %s %d/%d\n",prog,file_pdb_list[npdb],npdb+1,number_pdbs);
		else fprintf( stdout, "%s>    PDB    %s\n",prog,file_pdb_list[npdb]);
	}
	else {
		fprintf( stdout, "%s>    3DMAP    %s\n",prog,file_pdb_list[npdb]);
		fprintf( stdout, "%s>           Initial dimensions %dx%dx%d\n", prog, vol_hi->dim().x(), vol_hi->dim().y(), vol_hi->dim().z() ) ;
		fprintf( stdout, "%s>		    Grid Size %.3fx%.3fx%.3f\n", prog,
				vol_hi->units().x(), vol_hi->units().y(), vol_hi->units().z() );
	}
	if (backbone)
		fprintf( stdout, "%s>           Using only backbone\n",prog);

	fprintf( stdout, "%s>           DIM: Low pass %dx%dx%d\n", prog,vol_hi->dim().x(), vol_hi->dim().y(), vol_hi->dim().z());
	if(!pdb_option )
		fprintf( stdout, "%s>           DIM: For rotate %dx%dx%d\n",prog, vol_hi_backup->dim().x(), vol_hi_backup->dim().y(), vol_hi_backup->dim().z());
	fprintf( stdout, "%s>           Mass center HI %.3fx%.3fx%.3f\n", prog, cx_hi, cy_hi, cz_hi );
	fprintf( stdout, "%s>           Shift center  %.3fx%.3fx%.3f\n", prog,
			(vol_hi->dim().x())/2.0 - 0.5-cx_hi, (vol_hi->dim().y())/2.0 - 0.5-cy_hi, (vol_hi->dim().z())/2.0 - 0.5-cz_hi );
	if(pdb_option )
		fprintf( stdout, "%s>           Geo  center HI %.3fx%.3fx%.3f\n", prog, geometricCenter[0], geometricCenter[1], geometricCenter[2]);
}


// The low map eroded by the smallest radius of the high one.
void Fitting::make_mask()
{
	if (rout_hi[0]>rout_lo[1])
		fprintf( stdout, "%s>           Warning R max HI >> R max intern LO\n",prog);

	if (rout_hi[0]>rout_lo[0])
	{
		fprintf( stdout, "%s>           Warning R max HI >> R max LO\n",prog);
		mask=FOPS::erode_grid( vol_lo,grid,rout_lo[0],surf_radius);
	}
	else
		mask=FOPS::erode_grid( vol_lo,grid,rout_hi[0],surf_radius);

	if (FOPS::count_points(mask, 0.5)==0)
	{
		fprintf(stdout,"\n  Error->Mask empty. low-resolution map too small? '");
		exit(1);
	}
	FOPS::fillcenter_onmask(mask, cx_lo, cy_lo, cz_lo, Tsampling);
	fprintf( stdout, "%s>           Mask of feasible positions was generated\n",prog);
}
