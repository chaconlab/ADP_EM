// adp_em_opt
// ~/git/sbg/bin/adpem_opt ../groelr.sit 0.0000 10 6 2 0.00001 7 adpEM0001.pdb adpEM0002.pdb adpEM0003.pdb adpEM0012.pdb adpEM0005.pdb adpEM0006.pdb adpEM0007.pdb --fixed adpEM0001.pdb,adpEM0002.pdb



#define prog "adpem_opt" // Program name
#define VERSION "2.1" // Version code




#include <libvolume/include/floatops.h>
#include <libpdb/include/Macromolecule.h>
#include <libpdb/include/pdbIter.h>
#include <libtools/include/split.h>
#include <libadp/include/adp_refine.h>


#include <cli/CmdLine.h> // chacon::CmdLine, on top of TCLAP
#include <string>
#include <vector>
#include <limits.h>  // PATH_MAX: size of the name buffers
#include "nlopt.hpp"




using namespace TCLAP;
using namespace std;


float cutoff;
float res;
float rot_bounds;
float trans_bounds;
float accuracy;
int Filter_mode;

char file_map[PATH_MAX];   // input em map
char file_pdb[PATH_MAX];   // input em map
char base_name[PATH_MAX]; // Output files basename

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

vector<string>  fileNamesPDB;
vector<string>  fixedfileNamesPDB;
bool chimera; // True to enable Chimera specific output
bool BFW; // new opt form factor weights

typedef adp_multifit fdata;



// Unused nlopt objective (the correlation of several PDBs with the map); it reads i unset and
// cannot work, see opt-ccopt in ISSUES.md.
double CCOPT(unsigned n, const double *x, double */*grad*/, void *data) {

	fdata *d = (fdata *) data;
	double currx,curry,currz,newPosx,newPosy,newPosz,ux,uy,uz, sx,sy,sz;
	d->vol2->clear(0.0);
	d->dump->clear(0.0);
	double corrTotal=0;


	int i = 0,j; // i was read unset: CCOPT() is unused and cannot work (opt-ccopt in ISSUES.md)

	int num_pdb;

	num_pdb=n/6;


	ux=d->vol->units().x();
	uy=d->vol->units().y();
	uz=d->vol->units().z();


	float BFS[N_AMINO][14];
	pdbIter *iter_frag; // Iter to screen all fragments
	pdbIter *iter_res; // Iter to screen all segments
	Residue * res;
	Atom * atom;
	char * at_name;
	int resn;
	int cont;
	cont=0;
	float numberE;
	float BFS_L, BFS_VL, BFS_M, BFS_H;

	iter_frag = new pdbIter(d->pdb[i] );

	for (int k = 0; k < 30; k++ )
		for (int l = 0; l < 14; l++ )
			BFS[k][l]=0;

	// lateral chain factors
	BFS_VL=0.02;
	BFS_L= 0.20;
	BFS_M= 0.30;
	BFS_H= 0.40;





	for (int k = 0; k < 30; k++ )
	{


		BFS[k][0]=1.2; // N
		BFS[k][1]=1.2; // CA
		BFS[k][2]=1.2; // C
		BFS[k][3]=0.3; // 0

		if (k!=5)  // not GLY
		{
			BFS[k][4]=x[5]; // CB

			switch (k)
			{
			// less
			case 14: case 8: case 2: case 3: case 10:
				// ARG (14) LYS(8)  ASP(2) GLU (3) MET (10)
				for(int n=5;n<AA[k].natoms;n++)
					BFS[k][n]=BFS_L;
				break;
				// medium
			case 1: case 21: case 13:  case 11: case 16: case 15:
				// 1 CYS, 21 CYX, 13 GLN, 6 HIS, 25 HID, 26 HIE, 11 ASN, 16 THR, 15 SER
				for(int n=5;n<AA[k].natoms;n++)
					BFS[k][n]=BFS_M;
				break;
			default:
				// 19 TYR, 18 TRP, 0 ALA, 4 PHE, 12 PRO, 7 ILE, 9  LEU, 17 VAL
				for(int n=5;n<AA[k].natoms;n++)
					BFS[k][n]=BFS_H;
				break;
			}
		}

	}
	// oxigens.....
	BFS[2][6]=BFS_VL; // ASP OD1
	BFS[2][7]=BFS_VL; // ASP OD2
	BFS[3][7]=BFS_VL; // GLU OE1
	BFS[3][8]=BFS_VL; // ASP OE2
	BFS[13][7]=BFS_VL; // GLN OE1
	BFS[11][6]=BFS_VL; // ASN OD1
	BFS[16][5]=BFS_VL;  // THR OE1
	BFS[15][5]=BFS_VL;  // SER OD1
	BFS[19][11]=BFS_VL; // TYR OD1

	cont=0;
	for( iter_frag->pos_fragment = 0; !iter_frag->gend_fragment(); iter_frag->next_fragment() )
	{
		res = ( Residue * ) iter_frag->get_fragment();
		iter_res = new pdbIter(res);

		if(res->getClass() != pdb_residue) {

			if(res->getClass() == pdb_nucleotide) {
				/// NUCLEOTIDS
				for(iter_res->pos_atom=0; !iter_res->gend_atom(); iter_res->next_atom() ) {
					atom = ( Atom * ) iter_res->get_atom();
					at_name = atom->getName();
					numberE=atom->getElement()->number;
					if (numberE == 8 ) // O
						d->Ne[i][cont]=x[0];
					else if (numberE == 15 ) // P
						d->Ne[i][cont]=x[1]; //
					else if (numberE == 7 ) // N
						d->Ne[i][cont]=x[2];
					else if (numberE == 6 ) // C
						d->Ne[i][cont]=x[3];
					else
						d->Ne[i][cont]=0.0;
					cont++;
				}
			}
			else 	{

				/// HETERO
				for(iter_res->pos_atom=0; !iter_res->gend_atom(); iter_res->next_atom() ) {
					atom = ( Atom * ) iter_res->get_atom();
					at_name = atom->getName();
					numberE=atom->getElement()->number;
					if (numberE == 8 ) // O
						d->Ne[i][cont]=0.05;
					else if (numberE == 15 ) // P
						d->Ne[i][cont]=x[1]; //
					else if (numberE == 7 ) // N
						d->Ne[i][cont]=x[2];
					else if (numberE == 6 ) // C
						d->Ne[i][cont]=x[3];
					else if (numberE == 16 ) // S
						d->Ne[i][cont]=3.0;
					else if (numberE == 20 ) // CA
						d->Ne[i][cont]=0.05;
					else if (numberE == 26 ) // FE
						d->Ne[i][cont]=0.05;
					else if (numberE == 12 ) // MG
						d->Ne[i][cont]=0.1;
					else if (numberE == 25 ) // MN
						d->Ne[i][cont]=0.1;
					else if (numberE == 11 ) // NA
						d->Ne[i][cont]=0.1;
					else if (numberE == 30 ) // Zn
						d->Ne[i][cont]=0.1;
					else if (numberE == 28)  // Ni
						d->Ne[i][cont]=0.1;
					else if (numberE == 29 ) // Cu
						d->Ne[i][cont]=0.1;
					else if (numberE == 19.0 ) // K
						d->Ne[i][cont]=0.1;
					else
						d->Ne[i][cont]=0.35;




					cont++;
				}
			}
		}
		else  // PROTEIN
		{
			resn = resnum_from_resname( res->getName() );
			for(iter_res->pos_atom=0; !iter_res->gend_atom(); iter_res->next_atom() ) {
				atom = ( Atom * ) iter_res->get_atom();
				at_name = atom->getName();
				int detect=0;
				for(int n=0;n<AA[resn].natoms;n++)
				{
					if(strcmp(at_name,AA[resn].atom[n].atom_name)==0)
					{
						d->Ne[i][cont]=BFS[resn][n];
						cont++;detect=1;
						break;
					}
				}
				if (detect==0) {
					d->Ne[i][cont]=0;  // if not detected (??)
					if(strcmp(at_name," OXT")==0) {
						d->Ne[i][cont]=BFS_VL;
					}
					cont++;
				}
			}
		}
		delete iter_res;
	}
	delete iter_frag;



	for(i=0;i<num_pdb;i++) {


		sx=d->oldPosition[i]->geometricCenter[0]- d->pos.x();
		sy=d->oldPosition[i]->geometricCenter[1]- d->pos.y();
		sz=d->oldPosition[i]->geometricCenter[2]- d->pos.z();

		for (j=0;j<d->num_atoms[i];j++)
		{
			currx=d->coorde[i][j*3];
			curry=d->coorde[i][j*3+1];
			currz=d->coorde[i][j*3+2];

			newPosx= (currx +sx)/ux;
			newPosy= (curry +sy)/uy;
			newPosz= (currz +sz)/uz;

			d->dump->interpolateVoxel(vlPoint3f(newPosx,newPosy,newPosz), d->Ne[i][j]);

		}

	}

	FOPS::convoluteK_nopad ( d->dump, d->vol2, d->kernel, d->dim_vox, false);


	float *container_vol= (float *) d->vol->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	float *container_vol2= (float *) d->vol2->getVoxelVoidPtr(vlPoint3ui(0,0,0));

	double average1, average2, sigma1, sigma2,aux1, aux2;
	average1=0;
	average2=0;
	double sum2=0;
	double sum1=0;
	double counts=0;
	// calculate average
	for(long unsigned i=0;i<d->dim_vol;i++) {
		aux2=*(container_vol2+i);
		if (aux2>1E-15)
		{
			aux1=*(container_vol+i);
			average1+=aux1;
			average2+=aux2;
			sum1+=aux1*aux1;
			sum2+=aux2*aux2;
			counts+=1.0;}
	}
	average1/=counts;
	average2/=counts;
	sigma1= sum1/counts-average1*average1;
	sigma2= sum2/counts-average2*average2;
	corrTotal=0;
	for(long unsigned i=0;i<d->dim_vol;i++) {
		aux2=*(container_vol2+i);
		if (aux2>1E-15)
			corrTotal+= (aux2-average2)*(*(container_vol+i)-average1);
	}
	corrTotal/=(sqrt(sigma1)*sqrt(sigma2)*counts);

	return -1.0*corrTotal;
}


void parseOptions(int argc, char** argv)
{
    chacon::CmdLine cmd("adpem_opt", "Off-lattice rigid-body 6D fitting refinement tool", "0.9");
	//LECTURA DE PARAMETROS


	try {

		//
		// Define required arguments no labeled
		//

		SwitchArg Chimera("C","chimera", "Enables specific output for UCSF Chimera integration and disables other output files", cmd, true);

		SwitchArg bfw("","noBFW", "disable form factor weights", cmd, true);

		ValueArg<int> filter("f","filter","0 none (cross-correlation) or 1 Lapacian filter. By default, "
				"cross-correlation if resolution is better than 15 A or Laplacian filter otherwise.", false, 0,"int", cmd);

		ValueArg<float> rbonds("r","rb", "Rotational bounds in degrees (default )", false, 10.0,"float", cmd);

		ValueArg<float> tbonds("t","rt", "Translational bounds  in A (default 1.0)", false, 2.0,"float", cmd);

		ValueArg<float> acc("a","tol", "Tolerance/accuracy", false, 0.00001,"float", cmd);

		ValueArg<std::string> Name("o","name", "Output files basename. (default=adpEMopt)",false,"adpEMopt","string", cmd);

		ValueArg<std::string> fixed("","fixed", "Input fixed PDBs",false,"","pdb1,pdb2,pdb3..", cmd);

		UnlabeledValueArg<string> map("map","EM density map",true, "default","EM map", cmd);

		UnlabeledValueArg<float> cutoff_map("cutoff","EM density cutoff",true, 0.0, "Cutoff", cmd);

		UnlabeledValueArg<float> resolution("res","EM Resolution \n",true,15, "Resolution", cmd);

		UnlabeledMultiArg<string> multiPDB("fileName", "file names", false, "PDB1 PDB2 PDB3", cmd);


		// Parse the command line.
		cmd.parse(argc,argv);

		fileNamesPDB = multiPDB.getValue();



		if (bfw.isSet())
		{ BFW = false; }
		else BFW = true;


		copyName(file_map, sizeof(file_map), map.getValue(), "the EM map");

		if(fixed.isSet()) {
			fixedfileNamesPDB = split(fixed.getValue(), ",");
		}

		copyName(base_name, sizeof(base_name), Name.getValue(), "-o"); // Gets Output Basename


		cutoff = cutoff_map.getValue();

		res = resolution.getValue();

		rot_bounds = rbonds.getValue();
		trans_bounds = tbonds.getValue();
		accuracy =  acc.getValue();

		if(filter.isSet())
			Filter_mode   = filter.getValue();
		else
			Filter_mode = 0; // standard cross-correlation





		// Labeled arguments
		chimera = Chimera.isSet();


	} catch ( ArgException& e )
	{ cout << "  Error->" << e.error() << " " << e.argId() << endl; }




}


// Places the fixed structures in d.fixed, as a density smoothed with the kernel.
static void readFixedPdbs(fdata &d)
{
	Macromolecule *pdbA;
	Dimensions pdbAD;
	float *pdbAcoorde;
	float *pdbANe;
	int pdbAN;
	float currx,curry,currz;
	int i;

	for(i=0;i<(int)fixedfileNamesPDB.size() ;i++) {
		fprintf(stdout, "adpem_opt> %s", fixedfileNamesPDB[i].c_str() );
		copyName(file_pdb, sizeof(file_pdb), fixedfileNamesPDB[i], "--fixed");
		pdbA=new Macromolecule();
		pdbA->readPDB(file_pdb);
		pdbA->deleteHYDS();   // delete H
		pdbA->delete_waters(); // delete waters
		pdbAN=pdbA->get_num_atoms();
		fprintf(stdout, " %d Atoms ",pdbAN);
		pdbA->geoBox();
		pdbAD=Dimensions(pdbA->getDimension()); // a copy (a "new" here was never freed)
		// center PDB coordinates
		pdbA->centerBox();
		pdbA->coordMatrix(&pdbAcoorde);
		if (BFW)
		pdbA->getPtrAtomPropertyBFS(&pdbANe);
		else
		pdbA->getPtrAtomProperty(&pdbANe);

		fprintf(stdout," Cx %.3f %.3f %.3f -->  Fixed \n",pdbAD.geometricCenter[0],
				pdbAD.geometricCenter[1],pdbAD.geometricCenter[2] );

		for (int j=0;j<pdbAN;j++)
		{
			currx=(pdbAcoorde[j*3]   + pdbAD.geometricCenter[0]- d.pos.x())/d.vol->units().x();
			curry=(pdbAcoorde[j*3+1] + pdbAD.geometricCenter[1]- d.pos.y())/d.vol->units().y();
			currz=(pdbAcoorde[j*3+2] + pdbAD.geometricCenter[2]- d.pos.z())/d.vol->units().z();
			d.dump->interpolateVoxel(vlPoint3f(currx,curry,currz), pdbANe[j]);
		}
		free(pdbAcoorde);
		free(pdbANe);
		delete pdbA;

	}
	d.fixed=FOPS::convoluteK_nopad ( d.dump, d.fixed, d.kernel, d.dim_vox, false);
}

// Reads one structure to dock: its atoms, centre, and their weights.
static void loadMovingPdb(fdata &d, int i)
{
	fprintf(stdout,"adpem_opt> %s", fileNamesPDB[i].c_str() );
	d.pdb[i]=new Macromolecule();
	copyName(file_pdb, sizeof(file_pdb), fileNamesPDB[i], "the pdb input");
	d.pdb[i]->readPDB(file_pdb);
	d.pdb[i]->deleteHYDS();   // delete H
	d.pdb[i]->delete_waters(); // delete waters
	d.num_atoms[i]=d.pdb[i]->get_num_atoms();
	fprintf(stdout, " %d Atoms ",d.num_atoms[i]);
	// Center PDBs, store old position, make a copy
	d.pdb[i]->geoBox();
	d.oldPosition[i]=new Dimensions(d.pdb[i]->getDimension());
			fprintf(stdout," Cx %.3f %.3f %.3f ", d.oldPosition[i]->geometricCenter[0],
					d.oldPosition[i]->geometricCenter[1],d.oldPosition[i]->geometricCenter[2] );
	// center PDB coordinates
	d.pdb[i]->centerBox();
	// get coordinate matrix and NE in single raw
	d.pdb[i]->coordMatrix(&d.coorde[i]);
	//
	if (BFW)
	d.pdb[i]->getPtrAtomPropertyBFS(&d.Ne[i]);
	else d.pdb[i]->getPtrAtomProperty(&d.Ne[i]);
}

// Low resolution map of structure i, smoothed with the kernel (and the Laplacian if Filter_mode is 1).
// Returns the voxels to correlate with the EM map.
static float *lowResolutionMap(fdata &d, int i)
{
	float currx,curry,currz;
	float *container_vol2;

	d.vol2->clear(0.0);
	d.dump->clear(0.0);

	for (int j=0;j<d.num_atoms[i];j++)
	{
		currx=(d.coorde[i][j*3]   + d.oldPosition[i]->geometricCenter[0] - d.pos.x())/d.vol->units().x();
		curry=(d.coorde[i][j*3+1] + d.oldPosition[i]->geometricCenter[1] - d.pos.y())/d.vol->units().y();
		currz=(d.coorde[i][j*3+2] + d.oldPosition[i]->geometricCenter[2] - d.pos.z())/d.vol->units().z();
		d.dump->interpolateVoxel(vlPoint3f(currx,curry,currz), d.Ne[i][j]);

	}

	d.vol2=FOPS::convoluteK_nopad ( d.dump, d.vol2, d.kernel, d.dim_vox, false);

	if (Filter_mode==1) {
		d.dump=FOPS::convoluteK_nopad( d.vol2, d.dump,  adp_laplacian, 3 , false);
		container_vol2= (float *) d.dump->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	}
	else
		container_vol2= (float *) d.vol2->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	return container_vol2;
}

// Average and sigma of the low resolution map over its non-zero voxels; prints them.
static void averageMovingPdb(fdata &d, const float *container_vol2)
{
	double aux;
	double sum=0;
	double counts=0.0;

	d.average2=0;
	for(long unsigned i=0;i<d.dim_vol;i++) {
		aux=*(container_vol2+i);
		if (aux!=0) {
			d.average2+=aux;
			sum+=aux*aux;
			counts+=1.0;
		}
	}
	d.average2/=counts;
	d.sqrt_sigma2= sqrt(sum/counts-d.average2*d.average2);
	fprintf(stdout," avg %.3E sig %.3E",d.average2,d.sqrt_sigma2*d.sqrt_sigma2);
}

// Correlation between the EM map and the low resolution map of the current position; prints it.
static void correlateMovingPdb(fdata &d)
{
	float *container_vol;
	float *container_vol2;
	double corrTotal, aux;
	double counts=0.0;

	container_vol= (float *) d.vol->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	if (Filter_mode==1)
		container_vol2= (float *) d.dump->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	else container_vol2= (float *) d.vol2->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	double sum1,sum2, aux1;
	sum1=sum2=0; counts=0;
	d.average1=0;
	for(long unsigned i=0;i<d.dim_vol;i++) {
		aux=*(container_vol2+i);
		if (aux!=0)
		{
			aux1=*(container_vol+i);
			d.average1+=aux1;
			sum1+=aux1*aux1;
			counts+=1.0;}
	}
	d.average1/=counts;
	d.sqrt_sigma1= sqrt(sum1/counts-d.average1*d.average1);
	corrTotal=0;
	for(long unsigned i=0;i<d.dim_vol;i++) {
		aux=*(container_vol2+i);
		if (aux!=0)
			corrTotal+= (aux-d.average2)*(*(container_vol+i)-d.average1);
	}
	corrTotal/=(d.sqrt_sigma1*d.sqrt_sigma2*counts);
	fprintf(stdout," CC %.3f\n",corrTotal );
}

// Reads every structure to dock, and prints the correlation of its starting position.
static void readMovingPdbs(fdata &d, int num_pdb)
{
	for(int i=0;i<num_pdb;i++)
	{
		loadMovingPdb(d, i);
		float *container_vol2 = lowResolutionMap(d, i);
		averageMovingPdb(d, container_vol2);
		correlateMovingPdb(d);
	}
}

// Prints the solution of every structure, writes it to the Chimera file or to a PDF file.
static void printSolutions(fdata &d, int num_pdb, const std::vector<double> &x2, FILE *f_chimera)
{
	int i;
	Tcoor pos;
	char out_string[sizeof(base_name) + 20];

	for(i=0;i<num_pdb;i++)
	{
		//		Macromolecule *dummy_mol;

		//rotation (Mon: Watch out this and compare with ADP_EM...)
		pos[0] = x2[6*i ]   * 180 / M_PI;
		pos[1] = x2[6*i + 1]* 180 / M_PI;
		pos[2] = x2[6*i + 2]* 180 / M_PI;

		fprintf( stdout, "adpem_opt> %2d %7.3f %7.3f %7.3f %7.3f %7.3f %7.3f ", i + 1,
				d.oldPosition[i]->geometricCenter[0],
				d.oldPosition[i]->geometricCenter[1],
				d.oldPosition[i]->geometricCenter[2], pos[0],  pos[1] , pos[2]);


		if(chimera)
		{
			// Write the CoM of the input PDB (mol)
			fwrite(&d.oldPosition[i]->geometricCenter,sizeof(float),3,f_chimera);
			// Write the Solution Euler angles (ZXZ convention)
			fwrite(pos,sizeof(float),3,f_chimera);
		}

		EulerRot rot2( x2[i*6], x2[i*6+1], x2[i*6+2] );
		// d.pdb already center
		d.pdb[i]->applyAtoms(&rot2);


		//translation
		pos[0] = x2[(6*i)+3] + d.oldPosition[i]->geometricCenter[0];
		pos[1] = x2[(6*i)+4] + d.oldPosition[i]->geometricCenter[1];
		pos[2] = x2[(6*i)+5] + d.oldPosition[i]->geometricCenter[2];

		d.pdb[i]->moveAll(pos);

		sprintf( out_string, "%s%04d.pdb", base_name, i + 1 );
		//Escritura de la copia desplazada y rotada
		if (!chimera) {
		d.pdb[i]->writePDB(out_string);
		}
		//		//Escritura de la copia desplazada y rotada



		fprintf( stdout, "  %7.3f %7.3f %7.3f  %s\n",
				pos[0],  pos[1] , pos[2], out_string);



		if(chimera) {
			// Write the Solution Trans
			fwrite(pos,sizeof(float),3,f_chimera);

		}

	}
}

// Reads the EM map, crops and pads it, and sets the kernel and the Laplacian filter.
static void readEmMap(fdata &d)
{
	//Reading EM map
	fprintf( stdout,"adpem_opt>\n");
	fprintf( stdout, "adpem_opt> Reading EM map\n" );
	fprintf( stdout, "adpem_opt> Resolution %f cutoff %f\n",res, cutoff);

	d.vol=FOPS::readFile( file_map );

	fprintf( stdout,"adpem_opt> Original dimensions %d %d %d  Grid size %f \n",d.vol->dim().x(), d.vol->dim().y(), d.vol->dim().z(),d.vol->units().x());
	d.vol->getPosition(&d.pos);
	fprintf( stdout,"adpem_opt> Map origin  %f %f %f\n",d.pos.x(), d.pos.y(), d.pos.z());


	FOPS::add( d.vol, -cutoff );
	FOPS::threshold( d.vol, 1E-16 );
	d.vol=FOPS::crop( d.vol, 1E-16 ,true);
	// just in case laplacian
	d.vol=FOPS::padVolume( d.vol, vlDim( 1, 1, 1),true);
	fprintf( stdout,"adpem_opt> Cropped dimensions  %d %d %d\n",d.vol->dim().x(), d.vol->dim().y(), d.vol->dim().z());


	//compute kernel
	FOPS::compute_kernel_Gaussian( & d.kernel, & d.dim_vox,d.vol->units().x(), res, 3);
	fprintf( stdout,"adpem_opt> Computed Gaussian Kernel %d^3\n",d.dim_vox);


	d.vol->getPosition(&d.pos);
	d.dim_vol=d.vol->dim().x()*d.vol->dim().y()*d.vol->dim().z();
	fprintf( stdout,"adpem_opt> Final dimensions  %d %d %d  %d voxels\n",d.vol->dim().x(), d.vol->dim().y(), d.vol->dim().z(),d.dim_vol);
	fprintf( stdout,"adpem_opt> Map origin  %f %f %f\n",d.pos.x(), d.pos.y(), d.pos.z());


	d.vol2=new vlVolume(d.vol);
	d.dump=new vlVolume(d.vol);
	d.vol2->setPosition(d.pos);
	d.dump->setPosition(d.pos);


	switch ( Filter_mode )
	{
	case 0: fprintf( stdout, "adpem_opt> No Filtering (cross-correlation)\n" ); break;
	case 1: fprintf( stdout, "adpem_opt> Laplacian FT Filtering\n" );
	d.vol=FOPS::convoluteK_nopad( d.vol2, d.vol,  adp_laplacian, 3 , false);
	break;
	}




	d.vol2->clear(0.0);
	d.dump->clear(0.0);
}

// Average and sigma of the EM map over its non-zero voxels; prints them.
static void emMapStatistics(fdata &d)
{
	// precompute vol parameter for correlation
	d.dim_vol=d.vol->dim().x()*d.vol->dim().y()*d.vol->dim().z();
	vlVolIter<float, vlLayout::Linear> iter(d.vol);
	double aux;
	double sum=0;
	double counts=0.0;
	d.average1=0;
	do {

		aux=iter.get();
		if (aux!=0) {
			d.average1+=aux;
			sum+=aux*aux;
			counts+=1.0;
		}
	} while(iter.next());
	d.average1/=counts;
	d.sqrt_sigma1= sqrt(sum/counts-d.average1*d.average1);
	d.sqrtTotal1=sqrt(sum);

	fprintf( stdout,"adpem_opt> EM map avg %E sig %E\n",d.average1,d.sqrt_sigma1*d.sqrt_sigma1);
}

// adpem_opt: reads the map and the fitted PDBs, then refines the rigid-body position of each PDB
// with nlopt to maximise its correlation with the map and writes the refined PDBs.
int main( int argc, char * argv[] )
{
	int i;
	fdata d;
	int num_pdb;
	init_aminoacids(Rosseta,pdb);

	parseOptions(argc,argv);


	num_pdb=fileNamesPDB.size();

	// Reading & ization
	d.pdb=(Macromolecule**)malloc(sizeof(Macromolecule*)*num_pdb);
	d.oldPosition=(Dimensions**)malloc(num_pdb*sizeof(Dimensions*));
	d.coorde=(float**)malloc(sizeof(float*)*num_pdb);
	d.Ne=(float**)malloc(sizeof(float*)*num_pdb);

	d.num_atoms= (int *)malloc(sizeof(float)*num_pdb);


	readEmMap(d);
	emMapStatistics(d);

	// pending + laplacian....

	//Reading PDBs
	fprintf( stdout,"adpem_opt> Reading %d (+%d fixed) PDB files: \nadpem_opt>\n",num_pdb, (int)fixedfileNamesPDB.size()  );

	d.fixed=new vlVolume(d.vol);
	d.fixed->setPosition(d.pos);
	d.dump->setPosition(d.pos);
	d.fixed->clear(0.0);
	d.dump->clear(0.0);

	readFixedPdbs(d);

	readMovingPdbs(d, num_pdb);


	// optimization

	double f0,*x;
	x = (double *) malloc(sizeof(double) * num_pdb*6);
	std::vector<double> x2(6*num_pdb);
	for(i=0;i<num_pdb*6;i++) x[i]=x2[i]=0;

	// LCCOPT

	fprintf(stdout, "adpem_opt> \n");
	fprintf(stdout, "adpem_opt> NL optimization\n");
	fprintf(stdout, "adpem_opt> Tolerance %f U\n", accuracy);
	fprintf(stdout, "adpem_opt> Trans bounds [%7.3f %7.3f] A\n", -trans_bounds, trans_bounds);
	fprintf(stdout, "adpem_opt> Rot   bounds [%7.3f %7.3f] degrees \n", -rot_bounds, rot_bounds);
	if (Filter_mode==1)
		fprintf(stdout, "adpem_opt> Initial CC   %f\nadpem_opt>\n", multifit_LCC(num_pdb*6, x, NULL, &d));
	else
    	fprintf(stdout, "adpem_opt> Initial CC %f\nadpem_opt>\n", -1.0*multifit_CC(num_pdb*6, x, NULL, &d));

	fflush(stdout);

	// * Nopt implementation


	// Opt algorithm LN_BOBYQA
	nlopt::opt func(nlopt::LN_BOBYQA, num_pdb*6);

	// pending put a switch...
	if (Filter_mode==1)
		func.set_min_objective(multifit_LCC, &d);
	else
       func.set_min_objective(multifit_CC, &d);

	// INITIALIZATION
	std::vector<double> lb(6*num_pdb);
	std::vector<double> ub(6*num_pdb);

	// Bounds
	for(i=0;i<num_pdb;i++)
		for(int j=0;j<3;j++)
		{
			//Los giros no deben de ser mayores que el sampling introducido
			lb[i*6+j]= -rot_bounds/180.0*M_PI;
			ub[i*6+j]=   rot_bounds/180.0*M_PI;
			lb[i*6+j+3]= -trans_bounds;
			ub[i*6+j+3]=  trans_bounds;

		}


	//CCOPT
//
//
//
//
//



	func.set_lower_bounds(lb);
	func.set_upper_bounds(ub);

	func.set_xtol_rel(accuracy);
	func.set_xtol_abs(accuracy);

	// Performing the optimization
	func.optimize(x2, f0);

	// RESULTS

	FILE *f_chimera=NULL;

	if( !(f_chimera = fopen("chimera.bin","wb")) )
	{
		fprintf(stderr,"Sorry, unable to write binary chimera output file! Forcing exit!\n");
		exit(2);
	}

	fprintf( stdout, "adpem_opt>-------------------------------------------------------------------------------------------------\n");
	fprintf( stdout, "adpem_opt>	  Cx     Cy      Cz      Psi   Theta    Phi      X       Y       Z          File  \n");
	fprintf( stdout, "adpem_opt>-------------------------------------------------------------------------------------------------\n");

	printSolutions(d, num_pdb, x2, f_chimera);



	fprintf( stdout, "adpem_opt>\n");
	fprintf(stdout, "adpem_opt> Final   CC %f\nadpem_opt>\n", -f0);

	//  pending single file

	if(chimera)
		fclose(f_chimera);

	delete d.vol;
	delete d.vol2;
	delete d.dump;
	delete d.fixed;

	for(i=0;i<num_pdb;i++)
	{
		delete d.pdb[i];
		delete d.oldPosition[i];
		free(d.coorde[i]);
		free(d.Ne[i]);
	}
	free(d.pdb);
	free(d.oldPosition);
	free(d.coorde);
	free(d.Ne);
	free(d.num_atoms);
	free (d.kernel);
	free(x);
	return 0;
}
