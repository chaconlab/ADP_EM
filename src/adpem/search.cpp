/*
 * search.cpp
 *
 * Exhaustive search of adpem. Every search mode visits a set of translations; at
 * each one correlate_at() finds the best rotations with spherical harmonics.
 */

#include <algorithm>
#include <vector>

#include <libtools/include/Mersenne.h>
#include <libtools/include/indicator.h>
#include <libtools/include/checked_io.h>

#include "fitting.h"

// Progress bar, redrawn about a hundred times.
namespace {
struct Progress
{
	int total, every, done;
	Progress(int total_, int first=0) : total(total_), every(std::max(total_/100,1)), done(first) {}
	void step() { if (done % every == 0) indicator(stdout,(char *)"adpem>          ",done,total,40); done++; }
	void finish() { indicator(stdout,(char *)"adpem>          ",total,total,40); }
};
}


void Fitting::init_harmonics()
{
	int size = 2 * bw;
	int bw2 = bw * bw;
	int bw1 = bw + 1;
	int bw12 = bw1 * bw1;

	if ( wisFile )
	{
		fprintf( stdout, "%s>\n%s>  Getting wis data from %s\n%s>\n",prog,prog,file_wis,prog );
		FILE *wisdom = fopen( file_wis, "rt" );
		if ( wisdom == NULL )
		{
			printf( "  Error-> the wisdom file %s does not exist\n", file_wis );
			exit( 1 );
		}
		if ( fftwf_import_wisdom_from_file( wisdom ) == 0 )
		{
			printf( "  Error-> the wisdom information cannot be loaded. Are you sure %s is a valid wisdom file\n,", file_wis);
			fclose( wisdom );
			exit( 1 );
		}
		fclose( wisdom );
	}

	if (triFile)
	{
		long infoFile[2];
		int num_theta = bw12, num_lambda = ( bw1 * ( 4 * bw12 - 1 ) / 3 ) * 2;
		FILE *ftrig = fopen( file_tri, "rb" );
		fprintf( stdout, "%s>\nadpem>  Getting trig data %s\nadpem>\n",prog, file_tri );
		if ( ftrig == NULL )
		{
			fprintf( stdout, "ERROR: File %s cannot be opened\n", file_tri );
			exit( 1 );
		}
		buf_lambda = ( float * ) malloc( sizeof( float ) * num_lambda );
		buf_theta =  ( float * ) malloc( sizeof( float ) * num_theta );

		chacon::read_exact( infoFile, sizeof( long ), 2, ftrig, "trigInfo" );
		if ( infoFile[0] < num_theta || infoFile[1] < num_lambda )
		{
			fprintf( stdout, "ERROR: File trigInfo have not enough coefficients\n" );
			exit( 1 );
		}
		if ( int (fread( buf_theta, sizeof( float ), num_theta, ftrig )) < num_theta )
		{
			fprintf( stdout, "ERROR:thetaInfo cannot be read\n" );
			exit( 1 );
		}
		fseek( ftrig, ( sizeof( long ) * 2 ) + ( sizeof( float ) * infoFile[0] ), SEEK_SET );
		if ( int (fread( buf_lambda, sizeof( float ), num_lambda, ftrig )) < num_lambda )
		{
			fprintf( stdout, "ERROR:lambdaInfo cannot be read\n" );
			exit( 1 );
		}
		fclose( ftrig );
	}

	if ( dddFile )
	{
		vld = new vlDCoef();
		if( !vld->readf( file_ddd ) )
		{
			fprintf( stderr, "ERROR: unable to read the ddd file %s\n", file_ddd );
			exit( 1 );
		}
		fprintf( stdout, "adpem>\nadpem>  Geting ddd data from %s\nadpem>\n", file_ddd );
	}
	else
		vld = new vlDCoef( bw, 0.5 * M_PI );

	sizeIntegral = bw * ( 4 * bw * bw - 1 ) / 3;
	rcoeffs = ( float * ) malloc( sizeof( float ) * ( bw2 + bw ) / 2 );
	icoeffs = ( float * ) malloc( sizeof( float ) * ( bw2 + bw ) / 2 );
	rcoeffs2 = ( float * ) malloc( sizeof( float ) * ( bw2 + bw ) / 2 );
	icoeffs2 = ( float * ) malloc( sizeof( float ) * ( bw2 + bw ) / 2 );
	integralr = ( float * ) malloc( sizeof( float ) * sizeIntegral );
	integrali = ( float * ) malloc( sizeof( float ) * sizeIntegral );
	coef_corr = ( float * ) malloc( sizeof( float ) * size * size * (size +2) );

	plan = fftwf_plan_dft_c2r_3d( size, size, size, ( fftwf_complex * ) coef_corr, ( float * ) coef_corr, FFTW_ESTIMATE );
	memset( coef_corr, 0, sizeof( float ) * size * size * (size+2) );
}


// malloc that stops the program with a message naming the table when memory runs out.
static void *alloc_table(size_t bytes, const char *name)
{
	void *table = malloc( bytes );
	if ( table == NULL )
	{
		fprintf( stdout, "\nERROR: Falta memoria para %s\n", name );
		exit( 1 );
	}
	return table;
}


void Fitting::project_high()
{
	int i, j, l, tl, init, ind1;
	int num_iAux1 = 0, num_ind2 = 0, num_index = 0;
	float r2, tempj, tempr;
	vlPoint3f origin_hi;

	// range of distances between the centres
	limitmax = rout_lo[1] - rout_hi[0];
	if ( rin_hi[0] > 0 )
		limitmin = 0;
	else
		limitmin = rin_lo[0];
	point = limitmin;

	fprintf( stdout, "%s>           Trans limits min %.3f max: %.3f init %.3f\n", prog, limitmin, limitmax, point );
	if (!is_multiPDB)
		fprintf( stdout, "%s>\n%s> Step 2: Search...\n%s>\n",prog,prog, prog );

	vol_hi->getPosition(&origin_hi);
	mov2[0] = -( cx_hi * vol_hi->units().x() ) - origin_hi.x();
	mov2[1] = -( cy_hi * vol_hi->units().y() ) - origin_hi.y();
	mov2[2] = -( cz_hi * vol_hi->units().z() ) - origin_hi.z();

	// the high map stays fixed: its harmonics are computed once
	int radio_hi = radius( vol_hi );
	rho_max_hi = (rout_hi[1]+1);
	if (npdb!=0)
		sph_hi->reset_vlSpherical(bw, radio_hi);
	sph_hi = FOPS::volumetric_sampling_slow( vol_hi, rin_hi, rout_hi, rzero_hi, bw, radio_hi, cx_hi, cy_hi, cz_hi,rho_width,sph_hi );
	if (npdb<1)
		sph_hi->preComputation();

	// size of the tables
	for ( int contr = 1; contr < rho_max_hi; contr++ )
		for ( l = 0, tl = 0; l < bw; l++, tl += 2 )
		{
			num_index += tl - l + 1;
			num_ind2 += ( tl - l + 1 ) * ( tl - l + 2 );
		}

	t_index = ( int * ) alloc_table( sizeof( int ) * num_index, "t_index" );
	t_ind2 = ( int * ) alloc_table( sizeof( int ) * num_ind2, "t_ind2" );
	integralAux1 = ( twoFloat * ) alloc_table( sizeof( twoFloat ) * num_index, "integralAux1" );
	num_index = num_ind2 = 0;

	// Factors of the high map in the integral, in the order compute_corr() reads them:
	// t_ind2 has the position of the coefficients, t_index that of the result.
	tempr = 0;
	for ( int contr = 1; contr < rho_max_hi; contr++ )
	{
		sph_hi->sphCoef( contr, rcoeffs2, icoeffs2 );
		r2 = contr * contr;
		tempj = 0;
		for ( l = 0, tl = 0; l < bw; l++, tl += 2 )
		{
			init = ( l * ( tl * tl - 1 ) / 3 + ( l * l ) ) / 2;
			for ( i = l; i <= tl; i++ )
			{
				ind1 = seanindex( i - l, l, bw ); // i-l=m
				t_ind2[num_ind2] = ind1;
				num_ind2++;

				t_index[num_index] = ( init + ( i - l ) * ( tl + 1 ) ) + l;
				num_index++;

				integralAux1[num_iAux1] [0] = rcoeffs2[ind1] * r2;
				integralAux1[num_iAux1] [1] = icoeffs2[ind1] * r2;
				num_iAux1++;

				// normalisation
				if ( i != l )
					tempj += 2.0 * ( pow( rcoeffs2[ind1], 2 ) + pow( icoeffs2[ind1], 2 ) );
				else
					tempj += pow( rcoeffs2[ind1], 2 ) + pow( icoeffs2[ind1], 2 );

				for ( j = l; j <= tl; j++ )
				{
					t_ind2[num_ind2] = seanindex( j - l, l, bw ); // j-l=m'
					num_ind2++;
				}
			}
		}
		tempr += tempj * r2;
	}
	norm_hi = sqrt( tempr );

	if (DBUG)
	{
		fprintf( stdout, "%s>           Mass centers   LOW  %.3fx%.3fx%.3f\n", prog,cx_lo, cy_lo, cz_lo );
		fprintf( stdout, "%s>           Mass centers   HIGH %.3fx%.3fx%.3f\n", prog, cx_hi, cy_hi, cz_hi );
		fprintf( stdout, "%s>           Radii LOW  E %2d %2d I %2d %2d Z %2d %2d\n", prog,
				rout_lo[0], rout_lo[1], rin_lo[0], rin_lo[1], rzero_lo[0], rzero_lo[1] );
		fprintf( stdout, "%s>           Radii HIGH E %2d %2d I %2d %2d Z %2d %2d\n", prog,
				rout_hi[0], rout_hi[1], rin_hi[0], rin_hi[1], rzero_hi[0], rzero_hi[1] );
	}
}


// Runs the translational scan chosen by Search_mode (FFT, radial, mask or full) and frees the index
// tables of the projection.
void Fitting::search()
{
	t_search_core.restart();
	sph_lo = sph_hi; // reused for the samples of the low map

	switch ( Search_mode )
	{
	case 0:
	case 3: search_fft(); break;
	case 1: search_radial(); break;
	case 2: search_mask(); break;
	case 4: search_full(); break;
	}

	free(t_index);
	free(t_ind2);
	free(integralAux1);
}


// Samples the low-resolution map in spherical layers around (x,y,z), with or without the Laplacian
// filter and the triangle table.
void Fitting::sample_low(float x, float y, float z)
{
	if (triFile && Search_mode==2)
	{
		if (Filter_mode==0)
			sph_lo = FOPS::volumetric_sampling_fast( vol_lo, & rmax_lo, bw, rho_max_hi, x, y, z, buf_lambda, buf_theta, sph_lo );
		else
			sph_lo = FOPS::volumetric_sampling_fastL( vol_lo, & rmax_lo, bw, rho_max_hi, x, y, z, buf_lambda, buf_theta, sph_lo );
	}
	else
	{
		if (Filter_mode==0)
			sph_lo = FOPS::volumetric_sampling_fast( vol_lo, & rmax_lo, bw, rho_max_hi, x, y, z, rho_width, sph_lo );
		else
			sph_lo = FOPS::volumetric_sampling_fastL( vol_lo, & rmax_lo, bw, rho_max_hi, x, y, z, rho_width, sph_lo );
	}
}


// Best rotations with the high map centred at x,y,z, merged into corr_max2.
// Returns false if there is no density there.
bool Fitting::correlate_at(float x, float y, float z)
{
	explored++;
	sample_low( x, y, z );

	int rmax = std::min( rmax_lo, rho_max_hi );
	if ( rmax <= 0 && Search_mode != 2 ) // the mask search never checked it
		return false;

	int n = compute_corr( bw, integralAux1, sph_lo, rcoeffs, icoeffs, rmax, t_ind2, norm_hi, integralr, integrali,
			sizeIntegral, t_index, vld, coef_corr, plan, corr, dist_cut_rot, npeaks_point );
	npeaks2 = best_solutions( corr, n, corr_max2, npeaks_total, x, y, z, vol_lo->units().x(), dist_cut_rot, dist_cut_trans );
	return true;
}


float Fitting::full_points()
{
	return (vol_lo->dim().x()+Tsampling) * (vol_lo->dim().y()+Tsampling) * (vol_lo->dim().z()+Tsampling) / powf(Tsampling,3);
}


// ---------------------------------------------------------------------------
// Radial search: spheres around the centre of the map. It starts at the distance
// "point" and moves away in both directions, up to the limits or, outwards, until
// the correlation falls below 80% of the best one.
// ---------------------------------------------------------------------------
void Fitting::search_radial()
{
	bool visited[1000];
	float best_out = 10000000000000.0; // best correlation of the last outer shell
	float rho;

	fprintf( stdout, "%s\n%s>              Rho     Points   Max Corr         Time\n",prog,prog );
	fprintf( stdout, "%s>          ---------------------------------------------------\n",prog );

	memset( visited, 0, sizeof( visited ) );

	int rhobar = ( int )floor( point / Tsampling );
	int rhostep = 0;
	float best = 0;

	while ( true )
	{
		if ( ( rhobar + rhostep ) * Tsampling <= limitmax && !visited[rhobar + rhostep] && best_out >= 0.8 * best )
		{
			rho = ( rhobar + rhostep ) * Tsampling;
			visited[rhobar + rhostep] = true;
			best_out = explore_shell( rho );
			best = corr_max2[0] [0];
		}
		else if ( ( float )( rhobar - rhostep ) * Tsampling >= limitmin && !visited[rhobar - rhostep] )
		{
			rho = ( rhobar - rhostep ) * Tsampling;
			visited[rhobar - rhostep] = true;
			explore_shell( rho );
			best = corr_max2[0] [0];
		}
		else
		{
			rhostep++;
			if ( ( rhobar + rhostep ) * Tsampling > limitmax && ( rhobar - rhostep ) * Tsampling < limitmin )
				break;
		}
	}
}


// Points spread evenly over the sphere of radius rho.
float Fitting::explore_shell(float rho)
{
	Htimer t_explor;
	float ii, jj, kidx, h;
	float alpha = 0.0, betha = 0.0;
	float best = 0.0;

	t_explor.restart();
	float area = 2.0 * M_PI * rho / Tsampling;
	int points = ( int )ceil( area * area * 0.8 );
	if ( points < 1 )
		points = 1;

	for ( int p = 1; p <= points; p++ )
	{
		if ( points > 1 )
		{
			h = -1.0 + 2.0 * ( float )( p - 1 ) / ( float )( points - 1 );
			alpha = acos( h );
			if ( p == 1 || p == points )
				betha = 0.0;
			else
				betha = betha + 4.6 / sqrt( points * ( 1.0 - ( h * h ) ) );
		}

		if ( rho == 0 )
			shp2cart( 0, 0, 0, & ii, & jj, & kidx, cx_lo, cy_lo, cz_lo );
		else
			shp2cart( rho, alpha, betha, & ii, & jj, & kidx, cx_lo, cy_lo, cz_lo );

		if ( correlate_at( ii, jj, kidx ) && best < corr[0] [0] )
			best = corr[0] [0];
	}

	fprintf( stdout, "%s>           %8.3f %6d   %9.3f        %s\n", prog, rho, points, best, t_explor.print_time_sec() );
	return best;
}


// ---------------------------------------------------------------------------
// Mask search: grid points inside the eroded low map.
// ---------------------------------------------------------------------------
void Fitting::search_mask()
{
	std::vector<vlPoint3i> points;
	vlPoint3i pos;
	int total = 0;

	fprintf( stdout, "%s>           Mask search\n",prog);

	for( float ii=0;ii<(float)vol_lo->dim().x();ii+=Tsampling)
		for( float jj=0;jj<(float)vol_lo->dim().y();jj+=Tsampling)
			for( float kidx=0;kidx<(float)vol_lo->dim().z();kidx+=Tsampling)
			{
				total++;
				pos.x((unsigned int)floor(ii));
				pos.y((unsigned int)floor(jj));
				pos.z((unsigned int)floor(kidx));
				if ( FOPS::inMask( mask, pos ) )
					points.push_back( pos );
			}
	int npoints = points.size();
	fprintf( stdout, "%s>           Translational points to be scanned: %d (%.0f%% wrt full search)\n",prog,
			npoints,100*(float)npoints/full_points());

	Progress progress( npoints, 1 );
	for ( size_t p = 0; p < points.size(); p++ )
	{
		correlate_at( points[p].x(), points[p].y(), points[p].z() );
		progress.step();
	}

	fprintf( stdout, "\n%s>           Explored %d (mask %d not %d): time %s\n",prog,
			npoints, FOPS::count_points(mask, 0.5), total-npoints,  t_search_core.print_time_sec() );
	fprintf( stdout, "%s>           Max peaks %d (allowed %d)\n", prog,npeaks2, npeaks_total );
}


// ---------------------------------------------------------------------------
// Full search: the whole grid within the limits of distance between centres.
// ---------------------------------------------------------------------------
void Fitting::search_full()
{
	float distance;

	fprintf( stdout, "%s>           FULL search \n",prog);

	int npoints = full_points();
	fprintf( stdout, "%s>           Translational points to be scanned: %d (%.0f%% wrt full search)\n",prog,
			npoints,100*(float)npoints/full_points());
	fprintf( stdout, "%s>           Threshold rot %f trans %f\n",  prog, dist_cut_rot, dist_cut_trans);

	Progress progress( npoints );
	for ( float ii = 0; ii < ( float )vol_lo->dim().x(); ii += Tsampling )
		for ( float jj = 0; jj < ( float )vol_lo->dim().y(); jj += Tsampling )
			for ( float kidx = 0; kidx < ( float )vol_lo->dim().z(); kidx += Tsampling )
			{
				distance = sqrt( ( cx_lo - ii ) * ( cx_lo - ii ) + ( cy_lo - jj ) * ( cy_lo - jj )
						+ ( cz_lo - kidx ) * ( cz_lo - kidx ) );
				if ( !( distance < limitmin || distance > limitmax ) )
					correlate_at( ii, jj, kidx );
				progress.step();
			}
	progress.finish();
}


// ---------------------------------------------------------------------------
// FFT searches (modes 0 and 3): the grid points where the FFT correlation of both
// maps, for 20 random rotations, is high.
// ---------------------------------------------------------------------------

// Voxels with density: mean, variance, maximum and count, which starts at "count".
struct Stats { double average, sigma, maxp, count; };

// Maximum, mean and count of the positive voxels (count starts at the given value).
static Stats positive_stats(const float *voxel, long n, double count)
{
	double aux, sum = 0;
	Stats s = { 0, 0, -9999, count };

	for( long q=0; q<n; q++)
	{
		aux=voxel[q];
		if (aux>1E-15)
		{
			if (aux>s.maxp) s.maxp=aux;
			s.average+=aux;
			sum+=aux*aux;
			s.count+=1.0;
		}
	}
	s.average/=s.count;
	s.sigma= sum/s.count-s.average*s.average;
	return s;
}

// Number of voxels above limit.
static double count_above(const float *voxel, long n, double limit)
{
	double count=0;
	for( long q=0; q<n; q++)
		if (voxel[q]>limit)
			count+=1.0;
	return count;
}

static float *voxels(vlVolume *vol) { return (float *) vol->getVoxelVoidPtr(vlPoint3ui(0,0,0)); }


// FFT-guided search: only the translations where the FFT translational map is positive are scanned
// rotationally.
void Fitting::search_fft()
{
	vlPoint3f origin;

	fprintf( stdout, Search_mode==0 ? "%s>           FULL search \n" : "%s>           Mask FFT search \n",prog);

	vol_lo_backup->getPosition(&origin);
	vlVolume *map = fft_translation_map( origin );
	float *value = voxels( map );
	double counts = count_above( value, (long)map->dim().x()*map->dim().y()*map->dim().z(), 1E-15 );

	Tsampling=1.0;
	int npoints=ceil(counts);
	fprintf( stdout, "%s>           Translational points to be scanned: %d (%.0f%% wrt full search)\n", prog,
			npoints,100*(float)npoints/full_points());
	fprintf(stdout, Search_mode==0 ? "%s>            Threshold rot %f trans %f\n" : "%s>           Threshold rot %f trans %f\n",  prog, dist_cut_rot, dist_cut_trans);

	Progress progress( npoints );
	vlStep step=map->stepping();
	int stepx=step.x(), stepy=step.y(), stepz=step.z();
	for ( int x = 0; x < vol_lo->dim().x(); x++ )
		for ( int y = 0; y < vol_lo->dim().y(); y++ )
			for ( int z = 0; z < vol_lo->dim().z(); z++ )
				if ( value[stepx*x+stepy*y+stepz*z] > 1E-15 )
				{
					correlate_at( x, y, z );
					progress.step();
				}
	progress.finish();
	delete map;

	fprintf( stdout, "%s>           Explored %d: time %s\n", prog,
			explored,  t_search_core.print_time_sec() );
	fprintf( stdout, "%s>           Max peaks %d (allowed %d)\n", prog, npeaks2, npeaks_total );
}


// High map, without the filter, at the centre of the low one.
vlVolume *Fitting::centred_high(const vlPoint3f &origin)
{
	vlVolume *vol;

	if (pdb_option)
	{
		float mov3[3];
		Macromolecule *mol_copy;

		vol = new vlVolume(vol_lo_backup);
		vol->setPosition(origin);
		vol->clear(0);

		// The two modes always read the voxel size from different axes. It only
		// matters if the voxels are not cubic.
		mov3[0] = mov2[0] + cx_lo*vol->units().x() + origin.x();
		mov3[1] = mov2[1] + cy_lo*(Search_mode==0 ? vol->units().x() : vol->units().z()) + origin.y();
		mov3[2] = mov2[2] + cz_lo*(Search_mode==0 ? vol->units().x() : vol->units().y()) + origin.z();

		mol_copy = new Macromolecule(mol);
		mol_copy->moveAll( mov3 );
		mol_copy->project_Real(vol);
		delete mol_copy;
		return FOPS::convoluteK( vol, kernel2, dim_vox,true );
	}

	vol = new vlVolume(vol_hi_backup);
	prepos1.x(  diff[0] + cx_lo*vol_lo->units().x()+ origin.x());
	prepos1.y(  diff[1] + cy_lo*vol_lo->units().y()+ origin.y());
	prepos1.z(  diff[2] + cz_lo*vol_lo->units().z()+ origin.z());
	vol->setPosition(prepos1);

	prepos1.x(  diff[0] + origin.x());
	prepos1.y(  diff[1] + origin.y());
	prepos1.z(  diff[2] + origin.z());
	return vol;
}


// Map with the size of the low one, positive at the translations worth exploring.
// Mode 0 adds the correlations of all the rotations and keeps those over the mean;
// mode 3 takes the best rotation of each voxel and keeps at most the top 20%.
vlVolume *Fitting::fft_translation_map(const vlPoint3f &origin)
{
	bool add = (Search_mode==0);
	float smooth[27] = {
			0.02777777777778, 0.02777777777778, 0.02777777777778,
			0.02777777777778, 0.05555555555556, 0.02777777777778,
			0.02777777777778, 0.02777777777778, 0.02777777777778,
			0.02777777777778, 0.05555555555556, 0.02777777777778,
			0.05555555555556, 0.11111111111111, 0.05555555555556,
			0.02777777777778, 0.05555555555556, 0.02777777777778,
			0.02777777777778, 0.02777777777778, 0.02777777777778,
			0.02777777777778, 0.05555555555556, 0.02777777777778,
			0.02777777777778, 0.02777777777778, 0.02777777777778
	};
	vlVolume *fvol_lo, *fvol_hi, *fvol_rot, *fvol_sol=NULL;
	vlPoint3f forigin;
	Stats s;

	// both maps with the same padding
	fvol_lo = new vlVolume(vol_lo_backup);
	fvol_lo->setPosition(origin);
	fprintf( stdout, "%s>           FFT padding  from %d %d %d ", prog, fvol_lo->dim().x(), fvol_lo->dim().y(), fvol_lo->dim().z());
	fvol_lo=FOPS::padVolume( fvol_lo, vlDim( (fvol_lo->dim().x())/4,(fvol_lo->dim().y())/4,(fvol_lo->dim().z())/4),true);
	int nx=fvol_lo->dim().x();
	int ny=fvol_lo->dim().y();
	int nz=fvol_lo->dim().z();
	fprintf( stdout, "to  %d %d %d\n", nx, ny, nz);

	fvol_hi = centred_high( origin );
	fvol_hi = FOPS::padVolume( fvol_hi, vlDim( (nx-fvol_hi->dim().x())/2,(ny-fvol_hi->dim().y())/2,(nz-fvol_hi->dim().z())/2),true);
	fvol_hi->getPosition(&forigin);
	fvol_rot = new vlVolume(fvol_hi);
	fvol_rot->setPosition(forigin);
	if (!add)
	{
		fvol_sol = new vlVolume(fvol_hi);
		fvol_sol->setPosition(forigin);
		fvol_sol->clear(0);
	}

	long n = nz * ny * nx;
	unsigned long nfreq = nz * ny * (nx / 2 + 1);
	double scale = 1.0 / (double) (nz * ny * nx);
	float *rot = voxels( fvol_rot );
	fftwf_complex *a = (fftwf_complex *) malloc(nfreq * sizeof(fftwf_complex));
	fftwf_complex *b = (fftwf_complex *) malloc(nfreq * sizeof(fftwf_complex));
	fftwf_complex *c = (fftwf_complex *) calloc(nfreq, sizeof(fftwf_complex));
	fftwf_plan plan_lo = fftwf_plan_dft_r2c_3d(nz, ny, nx, voxels( fvol_lo ), a, FFTW_ESTIMATE);
	fftwf_plan plan_rot = fftwf_plan_dft_r2c_3d(nz, ny, nx, rot, b, FFTW_ESTIMATE);
	fftwf_plan plan_inv = fftwf_plan_dft_c2r_3d(nz, ny, nx, c, rot, FFTW_ESTIMATE);

	fftwf_execute(plan_lo);

	fprintf( stdout, "%s>           Testing 20 random rotations\n",prog);
	CRandomMersenne rg( (unsigned int) time(0) );
	for ( int trials = 0; trials < 20; trials++)
	{
		float psi=rg.Random()*M_PI*2.0;
		float theta=rg.Random()*M_PI*2.0;
		float phi=rg.Random()*M_PI;
		if (add)
			fvol_rot->clear(0);
		FOPS::rotate_interp(fvol_hi, fvol_rot, psi,theta,phi, 0);
		fftwf_execute(plan_rot);

		// product of one transform and the conjugate of the other
		for ( unsigned long q = 0; q < nfreq; q++)
		{
			double b_re = b[q][0]; // in double: the threshold of the search space depends on it
			if (!add)
				c[q][0] = c[q][1] = 0;
			c[q][0] += ( a[q][0] * b[q][0] + a[q][1] * b[q][1] )* scale;
			c[q][1] += ( a[q][0] * b[q][1] - a[q][1] * b_re )* scale;
		}
		if (add)
			continue;

		fvol_rot->clear(0);
		fftwf_execute(plan_inv);
		double average = positive_stats( rot, n, 0 ).average;
		float *sol = voxels( fvol_sol );
		for( long q=0; q<n; q++)
			if ( rot[q]>sol[q] && rot[q]>average )
				sol[q]=rot[q];
	}

	if (add)
	{
		fvol_rot->clear(0);
		fftwf_execute(plan_inv);
		double average = positive_stats( rot, n, 0 ).average;
		for( long q=0; q<n; q++)
		{
			rot[q]-=average;
			if ( !(rot[q] > 1E-15) ) rot[q]=0.0;
		}
		fprintf(stdout,"%s>           Search space %f  voxels %f\n", prog, average, count_above( rot, n, 1E-15 ));
		FOPS::moveCuadrants(&fvol_rot);
		fvol_rot=FOPS::convoluteK( fvol_rot, smooth, 3 ,true);
	}
	else
	{
		FOPS::moveCuadrants(&fvol_sol);
		delete fvol_rot;
		fvol_rot=FOPS::convoluteK( fvol_sol, smooth, 3 ,true);
	}

	fftwf_destroy_plan(plan_lo);
	fftwf_destroy_plan(plan_rot);
	fftwf_destroy_plan(plan_inv);
	free(a);
	free(b);
	free(c);
	delete fvol_lo;
	delete fvol_hi;

	// back to the size of the low map
	fprintf( stdout, "%s>           Resize from %d %d %d ", prog,
			fvol_rot->dim().x(),fvol_rot->dim().y(), fvol_rot->dim().z());
	fvol_rot=FOPS::padVolume( fvol_rot, vlDim( vol_lo_backup->dim().x()/2-fvol_rot->dim().x()/2,
			vol_lo_backup->dim().y()/2-fvol_rot->dim().y()/2, vol_lo_backup->dim().z()/2-fvol_rot->dim().z()/2),true);
	fprintf( stdout, "to  %d %d %d   \n", fvol_rot->dim().x(), fvol_rot->dim().y(), fvol_rot->dim().z());
	fvol_rot->setPosition(origin);

	rot = voxels( fvol_rot );
	n = (long)fvol_rot->dim().z() * fvol_rot->dim().y() * fvol_rot->dim().x();
	s = positive_stats( rot, n, 1 );
	if (add)
	{
		FOPS::threshold( fvol_rot, s.average );
		fprintf(stdout, "%s>           Search space %f %f %f voxels %f\n", prog, s.average, sqrt(s.sigma), s.maxp, count_above( rot, n, 1E-15 ));
	}
	else
	{
		float factor=1.0, kept;
		do {
			factor+=0.05;
			kept=count_above( rot, n, s.average*factor );
		} while (kept/s.count > 0.20);
		FOPS::threshold( fvol_rot, s.average*factor );
		printf("%s>           FFT CC %f %f %f %f\n",prog, s.average, sqrt(s.sigma), s.maxp, count_above( rot, n, 1E-15 ));
	}
	return fvol_rot;
}
