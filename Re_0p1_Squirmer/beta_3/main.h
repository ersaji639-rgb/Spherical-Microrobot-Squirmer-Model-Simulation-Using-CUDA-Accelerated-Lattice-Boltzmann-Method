// main.h
#ifndef MAIN_H
#define MAIN_H

#include <stdio.h>
#include <math.h>
#include <cuda_runtime.h>  
#include "kernel.h"       // Include the kernel header

extern "C" {

extern dim3 block;
extern dim3 grid;

 extern double *w; 
 extern int *cx; 
 extern int *cy; 
 extern int *cz;

 



extern double *node_Vx; 
extern double *node_Vy;
extern double *node_Vz;
extern double *node_rho;


extern double *f0;
extern double *f1;
extern double *f2;
extern double *f3;
extern double *f4;
extern double *f5;
extern double *f6;
extern double *f7;
extern double *f8;
extern double *f9;
extern double *f10;
extern double *f11;
extern double *f12;
extern double *f13;
extern double *f14;
extern double *f15;
extern double *f16;
extern double *f17; 
extern double *f18; 





extern double *feq0;
extern double *feq1;
extern double *feq2;
extern double *feq3;
extern double *feq4;
extern double *feq5;
extern double *feq6;
extern double *feq7;
extern double *feq8;
extern double *feq9;
extern double *feq10;
extern double *feq11;
extern double *feq12;
extern double *feq13;
extern double *feq14;
extern double *feq15;
extern double *feq16;
extern double *feq17; 
extern double *feq18; 


extern double *fprop0;
extern double *fprop1;
extern double *fprop2;
extern double *fprop3;
extern double *fprop4;
extern double *fprop5;
extern double *fprop6;
extern double *fprop7;
extern double *fprop8;
extern double *fprop9;
extern double *fprop10;
extern double *fprop11;
extern double *fprop12;
extern double *fprop13;
extern double *fprop14;
extern double *fprop15;
extern double *fprop16;
extern double *fprop17; 
extern double *fprop18; 


extern double *FGuo0;
extern double *FGuo1;
extern double *FGuo2;
extern double *FGuo3;
extern double *FGuo4;
extern double *FGuo5;
extern double *FGuo6;
extern double *FGuo7;
extern double *FGuo8;
extern double *FGuo9;
extern double *FGuo10;
extern double *FGuo11;
extern double *FGuo12;
extern double *FGuo13;
extern double *FGuo14;
extern double *FGuo15;
extern double *FGuo16;
extern double *FGuo17; 
extern double *FGuo18; 

 
 
 // Particle Variables and functions: 


	extern double *particle_Rx; 
	extern double *particle_Ry;
	extern double *particle_Rz; 
	extern double *particle_Wx; 
	extern double *particle_Wy; 
	extern double *particle_Wz; 
	extern double *particle_Wxm1; 
	extern double *particle_Wym1; 
	extern double *particle_Wzm1;
	extern double *particle_Fx; 
	extern double *particle_Fy; 
	extern double *particle_Fz; 
	extern double *particle_Tx; 
	extern double *particle_Ty; 
	extern double *particle_Tz; 
	extern double *particle_Vx;
	extern double *particle_Vy;
	extern double *particle_Vz;
	extern double *particle_Vxm1;
	extern double *particle_Vym1;
	extern double *particle_Vzm1;
	extern double *particle_Fx_addedMass;
        extern double *particle_Fy_addedMass;
        extern double *particle_Fz_addedMass;
        extern double *particle_Tx_addedMass; 
        extern double *particle_Ty_addedMass; 
        extern double *particle_Tz_addedMass; 
        extern double *particle_Fz_repulsion;
 
 
 
        extern double *phi_node_Fx;
        extern double *phi_node_Fy;
        extern double *phi_node_Fz; 
 
 
       extern double *DX; 
       extern double *DY; 
       extern double *DZ; 
 
       extern double *node_phi;  
  
       extern double *phi_Upx; 
       extern double *phi_Upy; 
       extern double *phi_Upz; 
       
        extern double *node_Vx_star;
	extern double *node_Vy_star;
	extern double *node_Vz_star;
 

 
 extern FILE *particle_PVFT;
 void write_particle_PVFT(); 
 
 
 
 // Start Carreaue 

extern double *node_NU;
extern double *node_OMEGA;
extern double *node_TAU;

extern double *node_Sxx; 
extern double *node_Sxy; 
extern double *node_Sxz; 
extern double *node_Syx; 
extern double *node_Syy; 
extern double *node_Syz; 
extern double *node_Szx; 
extern double *node_Szy; 
extern double *node_Szz; 

extern double *node_DMag; 



void initialize_node_viscosity(); 
void calculate_Sij(); 
void calculate_DMag();
void calculate_node_mu(); 

// end Carreaue 
 
 
 
 
 //Squirmer things start 
 
 	extern double *SQUIRMER_Ex; 
	extern double *SQUIRMER_Ey; 
	extern double *SQUIRMER_Ez; 
 
 
 	extern double *phi_node_squirmer_VxSURF; 
	extern double *phi_node_squirmer_VySURF; 
	extern double *phi_node_squirmer_VzSURF;
 
 // Squirmer things end 
 
 
 
 
 
 // Rerun load and save function def: 
 

 
void write_particle_rerun_data();
int load_particle_rerun_data();
void write_node_data_for_rerun();
void load_variable_from_file(double *var, const char *filename);
void load_node_data_from_rerun(); 


 
 
 
 
 
 
 
 
    void set_D3Q19_parameters();
    
    void allocate_multiple_memory(); 
    void allocate_memory(double **var); 
    
    void write_variable_to_file(double *var, const char *filename);  
    void write_multiple_variables_to_files(); 
   
     void write_mid_plane_data_to_file(double *var, const char *filename); 
    void write_multiple_mid_plane_variables_to_files(); 
   
    void initialize_node_variables(); 
    
    void initialize_distributions(); 
    
    
    void calculate_equilibrium_distributions(); 
    
    void calculate_forcing_term(); 
    
    void collision(); 
    
    void streaming(); 
    
    void apply_boundary_conditions();  
    
    void calculate_macroscopic_quantities();  
    
    void free_memory(); 
    
    
    
    
    
    // Particle fn declaration 
     void initialize_particle_PVFT(); 
    
    
     void initialize_phi_node_F();
    
    void update_particle_translation_velocity(); 
    
    void update_particle_angular_velocity(); 
    
    void update_particle_position();  
    
    void particle_repulsionForce(); 
    
    void calcuate_DXDY(); 
    
    void calculate_phi();  
    
    void calculate_phi_Up(); 
    
    void calculate_rho_u_v_star(); 
    
    void calculate_phi_node_F(); 
    
    void update_node_V(); 
    
    void calculate_hydrodynamic_quantites();
    
    // Squirmer part: 
    void calculate_squirmer_orientation(); 
    void calculate_squirmer_surf_velocity_components(); 
    // End Sq part: 
   
}

#endif // MAIN_H

