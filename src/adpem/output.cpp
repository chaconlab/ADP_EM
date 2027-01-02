/*
 * output.cpp
 *
 * Saves the solutions of adpem: fitted structures or maps, and the Chimera file.
 */

#include "fitting.h"

// Rotation of solution i of a list. The fitted structure turns the opposite way.
static EulerRot *solution_rotation(float *list[], int i)
{
	return new EulerRot( ( 2 * M_PI ) - list[3] [i], ( 2 * M_PI ) - list[2] [i], ( 2 * M_PI ) - list[1] [i] );
}


void Fitting::save_solutions()
{
	if (chimera)
		open_chimera();

	fprintf( stdout, "%s> Step 3: Saving Solutions...\n%s>\n",prog,prog );
	fprintf( stdout, "%s>\n",prog);
	fprintf( stdout, "%s> Center PDB  at %7.4f %7.4f %7.4f\n",prog, mov2[0],mov2[1],mov2[2]);
	fprintf( stdout, "%s> -------------------------------------------------------------------------\n" ,prog);
	fprintf( stdout, "%s>        Psi   Theta     Phi         X        Y        Z    Corr\n",prog );
	fprintf( stdout, "%s> -------------------------------------------------------------------------\n",prog );

	if (refFile)
	{
		mol_ref=new Macromolecule();
		mol_ref->readPDB(file_ref);
	}

	for ( int i = 0; i < nsolutions; i++ )
	{
		if (is_multiPDB)
			save_multiple( i );
		else if (pdb_option)
			save_structure( i );
		else
			save_map( i );
	}

	fprintf( stdout, "%s> --------------------------------------------------------------------------\n",prog);
	if(pdb_option)
		fprintf( stdout, "%s>\n%s>         Saved in %s[1-%d].pdb files\n", prog, prog,base_name, nsolutions);
	else
		fprintf( stdout, "%s>\n%s>         Saved in %s[1-%d] mrc files\n", prog,prog, base_name, nsolutions);

	if (chimera)
		fclose(f_chimera);
}


// Opens the Chimera output: chimera.bin (binary, starting with the structure centre) or the text
// command file.
void Fitting::open_chimera()
{
	if(chimbin)
	{
		fprintf( stdout, "%s> Saving solutions in chimera.bin file\n%s>\n", prog,prog);
		if( !(f_chimera = fopen("chimera.bin","wb")) )
		{
			fprintf(stderr,"Sorry, unable to write binary chimera output file! Forcing exit!\n");
			exit(2);
		}
		fwrite(mov2,sizeof(float),3,f_chimera); // centre of the input structure
	}
	else
	{
		fprintf( stdout, "%s> Saving solutions in chimera.txt file\n%s>\n",prog,prog );
		if( !(f_chimera = fopen("chimera.txt","w")) )
		{
			fprintf(stderr,"Sorry, unable to write text chimera output file! Forcing exit!\n");
			exit(2);
		}
		fprintf(f_chimera, "CoM_Pdb: %10.6f %10.6f %10.6f\n",mov2[0],mov2[1],mov2[2]);
	}
}


// Centre and Euler angles (ZXZ convention) of solution i.
void Fitting::chimera_solution(int i, const Tcoor mov, EulerRot *rot)
{
	if(chimbin)
	{
		fwrite(mov,sizeof(float),3,f_chimera);
		for ( int j = 3; j > 0; j-- )
		{
			float angle = corr_max2[j] [i] * 180 / M_PI;
			fwrite(&angle,sizeof(float),1,f_chimera);
		}
	}
	else
	{
		fprintf(f_chimera, "%3d CoM_Sol: %10.6f %10.6f %10.6f\n", i+1, mov[0], mov[1], mov[2]);
		fprintf(f_chimera, "%3d Euler: %10.6f %10.6f %10.6f\n", i+1, (2*M_PI)-corr_max2[3][i], (2*M_PI)-corr_max2[2][i], (2*M_PI)-corr_max2[1][i]);
		fprintf(f_chimera, "%3d RotMatrix: %10.6f %10.6f %10.6f\n", i+1, rot->matrix[0][0], rot->matrix[0][1], rot->matrix[0][2]);
		fprintf(f_chimera, "               %10.6f %10.6f %10.6f\n", rot->matrix[1][0], rot->matrix[1][1], rot->matrix[1][2]);
		fprintf(f_chimera, "               %10.6f %10.6f %10.6f\n", rot->matrix[2][0], rot->matrix[2][1], rot->matrix[2][2]);
	}
}


// Moves the structure to the origin, rotates it and moves it to its place.
static void place(Macromolecule *mol, Tcoor to_origin, EulerRot *rot, Tcoor to_place)
{
	mol->moveAll( to_origin );
	mol->applyAtoms( rot );
	mol->moveAll( to_place );
}


static void write_fitted(Macromolecule *mol, int i)
{
	char out_string[sizeof(base_name) + 20];

	sprintf( out_string, "%s%04d.pdb", base_name, i + 1 );
	mol->writePDB( out_string );
}


// Writes solution i of a multi-PDB search: reads its PDB, places it with the solution's rotation
// and translation and saves it.
void Fitting::save_multiple(int i)
{
	if (save_files)
	{
		Tcoor mov;
		Macromolecule *mol2 = new Macromolecule();
		EulerRot *rot = solution_rotation( corr_max_total, i );

		mol2->readPDB(corr_names[i]);
		mov[0] = ( corr_max_total[4] [i] * vol_lo->units().x() ) + origin_lo.x();
		mov[1] = ( corr_max_total[5] [i] * vol_lo->units().y() ) + origin_lo.y();
		mov[2] = ( corr_max_total[6] [i] * vol_lo->units().z() ) + origin_lo.z();
		place( mol2, centers[i], rot, mov );
		write_fitted( mol2, i );
		delete rot;
		delete mol2;
	}
	fprintf( stdout, "%s> %2d %7.2f %7.2f %7.2f  %6.2f %6.2f %6.2f   %6.3f  %s\n",prog, i + 1,
			corr_max_total[1] [i] * 180 / M_PI, corr_max_total[2] [i] * 180 / M_PI,
			corr_max_total[3] [i] * 180 / M_PI, corr_max_total[4] [i], corr_max_total[5] [i],
			corr_max_total[6] [i], corr_max_total[0] [i], corr_names[i] );
}


// Writes solution i of a single-PDB search: Chimera record, fitted PDB and, with a reference, its
// RMSD.
void Fitting::save_structure(int i)
{
	Tcoor mov;
	Macromolecule *mol2 = new Macromolecule(mol);
	EulerRot *rot = solution_rotation( corr_max2, i );

	mov[0] = ( corr_max2[4] [i] * vol_lo->units().x() ) + origin_lo.x();
	mov[1] = ( corr_max2[5] [i] * vol_lo->units().y() ) + origin_lo.y();
	mov[2] = ( corr_max2[6] [i] * vol_lo->units().z() ) + origin_lo.z();

	if (chimera)
		chimera_solution( i, mov, rot );
	if (save_files || refFile)
		place( mol2, mov2, rot, mov );
	if (save_files)
		write_fitted( mol2, i );

	float rmsd_value = 0;
	if (refFile)
		rmsd_value = mol2->rmsd(mol_ref);
	delete rot;
	delete mol2;

	fprintf( stdout, "%s> %2d %7.2f %7.2f %7.2f  %8.4f %8.4f %8.4f  %6.3f", prog,i + 1,
			corr_max2[1] [i] * 180 / M_PI,  corr_max2[2] [i] * 180 / M_PI,
			corr_max2[3] [i] * 180 / M_PI,  mov[0],mov[1],mov[2], corr_max2[0][i]);
	if (refFile)
		fprintf( stdout, " %f", rmsd_value );
	fprintf( stdout, "\n" );
}


// Prints solution i of a map-in-map search and writes the second map rotated and moved into place.
void Fitting::save_map(int i)
{
	char out_string[196];
	vlPoint3f position;

	fprintf( stdout, "adp_vol_em> %2d %7.2f %7.2f %7.2f  %6.2f %6.2f %6.2f   %6.3f\n", i + 1,
			corr_max2[1] [i] * 180 / M_PI,  corr_max2[2] [i] * 180 / M_PI,
			corr_max2[3] [i] * 180 / M_PI,  corr_max2[4] [i], corr_max2[5] [i],
			corr_max2[6] [i], corr_max2[0] [i] );

	vlVolume *vol = new vlVolume(vol_hi_backup);
	vol->clear(0);
	FOPS::rotate_interp(vol_hi_backup, vol, ( 2 * M_PI ) - corr_max2[3] [i],( 2 * M_PI ) - corr_max2[2] [i],( 2 * M_PI ) - corr_max2[1] [i], 0);

	position.x( prepos1.x()  + corr_max2[4][i]*vol_lo->units().x() );
	position.y( prepos1.y()  + corr_max2[5][i]*vol_lo->units().y() );
	position.z( prepos1.z()  + corr_max2[6][i]*vol_lo->units().z() );
	vol->setPosition(position);

	sprintf( out_string, "adpEM%04d.mrc", i + 1 );
	FOPS::writeFile(vol,out_string);
	delete vol;
}
