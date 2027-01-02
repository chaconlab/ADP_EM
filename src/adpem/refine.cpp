/*
 * refine.cpp
 *
 * Off-lattice refinement of the solutions of the search, with the scores of
 * chaconlib's libadp, and removal of duplicates.
 */

#include <nlopt.hpp>

#include "fitting.h"

// Data of the scores.
static adp_fit d;

// Low map of the search while refine_setup_map() has the original one in its place.
static struct { vlVolume *vol, *backup; float cx, cy, cz; } resampled;


// Chooses the map the refinement works on (the resampled one after a fast search) and computes its
// mean density for the correlation.
void Fitting::refine_setup_map()
{
	double aux, sum=0.0, counts=0.0;

	if (goFast) // back to the original sampling
	{
		if (is_multiPDB) // the next structure is searched in the resampled map
		{
			resampled.vol = vol_lo;
			resampled.backup = vol_lo_backup;
			resampled.cx = cx_lo;
			resampled.cy = cy_lo;
			resampled.cz = cz_lo;
		}
		else
		{
			delete vol_lo;
			delete vol_lo_backup;
		}
		vol_lo = new vlVolume(vol_lo_backup_nofast);
		vol_lo_backup = new vlVolume(vol_lo_backup_nofast);
		cx_lo=vol_lo_backup_nofast->dim().x()/2.0-0.5;
		cy_lo=vol_lo_backup_nofast->dim().y()/2.0-0.5;
		cz_lo=vol_lo_backup_nofast->dim().z()/2.0-0.5;
	}

	d.vol=new vlVolume(vol_lo_backup);
	vol_lo_backup->getPosition(&d.pos);
	d.vol->setPosition(d.pos);
	if (Filter_mode==1)
	{
		d.vol=FOPS::convoluteK_nopad( vol_lo_backup, d.vol,  adp_laplacian, 3 , false);
		d.vol->setPosition(d.pos);
	}
	d.dim_vol=d.vol->dim().x()*d.vol->dim().y()*d.vol->dim().z();

	vlVolIter<float, vlLayout::Linear> iter(d.vol);
	d.average1=0;
	do {
		aux=iter.get();
		d.average1+=aux;
		sum+=aux*aux;
		counts+=1.0;
	} while(iter.next());
	d.average1/=counts;
	d.sqrt_sigma1= sqrt(sum/counts-d.average1*d.average1);
	d.sqrtTotal1=sqrt(sum);

	d.vol->getPosition(&d.pos);
	d.vol2=new vlVolume(d.vol);
	d.dump=new vlVolume(d.vol);
	d.vol2->setPosition(d.pos);
	d.dump->setPosition(d.pos);
	d.vol2->clear(0.0);
	d.dump->clear(0.0);

	FOPS::compute_kernel_Gaussian( & d.kernel, & d.dim_vox,d.vol->units().x(), resolution, sigma_factor);
}


void Fitting::restore_low()
{
	if (resampled.vol == NULL)
		return;
	delete vol_lo;
	delete vol_lo_backup;
	vol_lo = resampled.vol;
	vol_lo_backup = resampled.backup;
	cx_lo = resampled.cx;
	cy_lo = resampled.cy;
	cz_lo = resampled.cz;
	resampled.vol = resampled.backup = NULL;
}


// Copies the structure (backbone only if requested), moves it to the map frame and fills the
// coordinate and electron arrays that the refinement objective uses.
void Fitting::refine_setup_structure()
{
	d.pdb = new Macromolecule(backbone ? molbb : mol);
	d.pdb->moveAll( mov2 );
	d.num_atoms=d.pdb->get_num_atoms();
	d.oldPosition=(Dimensions*)malloc(sizeof(Dimensions));
	d.oldPosition->geometricCenter[0]=cx_lo*d.vol->units().x();
	d.oldPosition->geometricCenter[1]=cy_lo*d.vol->units().y();
	d.oldPosition->geometricCenter[2]=cz_lo*d.vol->units().z();

	d.pdb->coordMatrix(&d.coorde);
	if (BFW)
		d.pdb->getPtrAtomPropertyBFS(&d.Ne);
	else
		d.pdb->getPtrAtomProperty(&d.Ne);
}


// The solutions are scored again, sorted, and the best ones optimised.
void Fitting::refine()
{
	const float accuracy=0.0001;
	double (*score)(unsigned, const double *, double *, void *) = (Filter_mode==0) ? fit_CC : fit_LCC;
	const double x[6]={0,0,0,0,0,0}; // no displacement
	std::vector<double> x2(6), lb(6), ub(6);
	double f0;
	int i, p;

	fprintf(stdout, "%s>\n%s>           Off lattice optimization\n%s>\n",prog,prog,prog);

	refine_setup_map();
	refine_setup_structure();

	nlopt::opt func(nlopt::LN_BOBYQA, 6);
	func.set_max_objective(score, &d);

	// one step of the search in every direction
	for( i=0;i<3;i++)
	{
		lb[i]= -M_PI/bw*1.0;
		ub[i]=  M_PI/bw*1.0;
		lb[i+3]= -Tsampling*vol_hi->units().x()*1.0;
		ub[i+3]=  Tsampling*vol_hi->units().x()*1.0;
	}
	func.set_lower_bounds(lb);
	func.set_upper_bounds(ub);
	func.set_xtol_rel(accuracy);
	func.set_xtol_abs(accuracy);

	for ( p = 0; p < npeaks2 ; p++ )
	{
		for(i=0;i<3;i++)
			corr_max2[i+4] [p]*=(vol_hi->units().x()/d.vol->units().x());
		for(i=0;i<6;i++)
			d.sol[i]=corr_max2[i+1] [p];
		corr_max2[0][p]=score(6, x, NULL, &d);
	}
	sort_solutions( corr_max2, npeaks2 );

	int npeaks_opt=nsolutions+ceil(nsolutions*0.2)+1;
	if (npeaks_opt> npeaks2 ) npeaks_opt=npeaks2;

	for ( p = 0; p < npeaks_opt ; p++ )
	{
		for(i=0;i<6;i++)
		{
			x2[i]=0;
			d.sol[i]=corr_max2[i+1] [p];
		}
		fprintf(stdout, "%s>           Sol %d\n",prog,p);
		fprintf(stdout, "%s>            %6.3f %6.3f %6.3f  %6.3f %6.3f %6.3f",prog,
				(d.sol[0]+x[0])* 180 / M_PI,(d.sol[1]+x[1])* 180 / M_PI,(d.sol[2]+x[2])* 180 / M_PI,
				d.sol[3]+x[3],  d.sol[4]+x[4],d.sol[5]+x[5]);
		fprintf(stdout, " -> %6.3f\n", score(6, x, NULL, &d));

		func.optimize(x2, f0);

		fprintf(stdout, "%s>            %6.3f %6.3f %6.3f  %6.3f %6.3f %6.3f -> %6.3f\n%s>\n",prog,
				(d.sol[0]+x2[0])* 180 / M_PI,(d.sol[1]+x2[1])* 180 / M_PI,(d.sol[2]+x2[2])* 180 / M_PI,
				d.sol[3]+x2[3],d.sol[4]+x2[4],d.sol[5]+x2[5],
				f0,prog);
		corr_max2[0][p]=f0;
		for(i=0;i<6;i++)
			corr_max2[i+1][p]=d.sol[i]+x2[i];
	}
	fprintf(stdout, "%s>\n",prog);

	sort_solutions( corr_max2, npeaks2 );
	refine_release();
}


void Fitting::refine_release()
{
	delete d.vol;
	delete d.vol2;
	delete d.dump;
	free(d.kernel);
	delete d.pdb;
	free(d.oldPosition);
	free(d.coorde);
	free(d.Ne);
	d.vol = d.vol2 = d.dump = NULL;
	d.kernel = NULL;
	d.pdb = NULL;
	d.oldPosition = NULL;
	d.coorde = d.Ne = NULL;
}


// Of the solutions closer than the thresholds only the best one is kept.
void Fitting::remove_duplicates()
{
	int i, j, p;

	npeaks = 1;
	for ( p = 1; p < npeaks2; p++ )
	{
		for ( i = 0; i < npeaks; i++ )
			if ( distance_motions_trc( corr_max2, corr_max2, p, i, dist_cut_rot, vol_lo->units().x() ))
				break;

		if ( i == npeaks ) // new
		{
			if ( p != npeaks )
				for ( j = 0; j < 10; j++ )
					corr_max2[j] [npeaks] = corr_max2[j] [p];
			npeaks++;
		}
		else if ( corr_max2[0] [p] > corr_max2[0] [i] )
			for ( j = 0; j < 10; j++ )
				corr_max2[j] [i] = corr_max2[j] [p];
	}
	sort_solutions( corr_max2, npeaks );
}
