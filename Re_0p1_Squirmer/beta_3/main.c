#include <stdio.h>
#include <math.h>
#include <cuda_runtime.h>  
#include "kernel.h"   
#include "main.h" 
#include "parameter.h" 
#include <sys/stat.h>
#include <sys/types.h>






double *w; 
int *cx; 
int *cy; 
int *cz;

dim3 block;
dim3 grid;

double *node_Vx; // Definition of node_Vx
double *node_Vy;
double *node_Vz;
double *node_rho;


double *f0;
double *f1;
double *f2;
double *f3;
double *f4;
double *f5;
double *f6;
double *f7;
double *f8;
double *f9;
double *f10;
double *f11;
double *f12;
double *f13;
double *f14;
double *f15;
double *f16;
double *f17; 
double *f18; 





double *feq0;
double *feq1;
double *feq2;
double *feq3;
double *feq4;
double *feq5;
double *feq6;
double *feq7;
double *feq8;
double *feq9;
double *feq10;
double *feq11;
double *feq12;
double *feq13;
double *feq14;
double *feq15;
double *feq16;
double *feq17; 
double *feq18; 


double *fprop0;
double *fprop1;
double *fprop2;
double *fprop3;
double *fprop4;
double *fprop5;
double *fprop6;
double *fprop7;
double *fprop8;
double *fprop9;
double *fprop10;
double *fprop11;
double *fprop12;
double *fprop13;
double *fprop14;
double *fprop15;
double *fprop16;
double *fprop17; 
double *fprop18; 


double *FGuo0;
double *FGuo1;
double *FGuo2;
double *FGuo3;
double *FGuo4;
double *FGuo5;
double *FGuo6;
double *FGuo7;
double *FGuo8;
double *FGuo9;
double *FGuo10;
double *FGuo11;
double *FGuo12;
double *FGuo13;
double *FGuo14;
double *FGuo15;
double *FGuo16;
double *FGuo17; 
double *FGuo18; 




// Particle Variables and functions: 


	double *particle_Rx; 
	double *particle_Ry;
	double *particle_Rz; 
	double *particle_Wx; 
	double *particle_Wy; 
	double *particle_Wz; 
	double *particle_Wxm1; 
	double *particle_Wym1; 
	double *particle_Wzm1;
	double *particle_Fx; 
	double *particle_Fy; 
	double *particle_Fz; 
	double *particle_Tx; 
	double *particle_Ty; 
	double *particle_Tz; 
	double *particle_Vx;
	double *particle_Vy;
	double *particle_Vz;
	double *particle_Vxm1;
	double *particle_Vym1;
	double *particle_Vzm1;
	double *particle_Fx_addedMass;
        double *particle_Fy_addedMass;
        double *particle_Fz_addedMass;
        double *particle_Tx_addedMass; 
        double *particle_Ty_addedMass; 
        double *particle_Tz_addedMass; 
        double *particle_Fz_repulsion;

       double *phi_node_Fx;
       double *phi_node_Fy;
       double *phi_node_Fz;
       
       double *DX; 
       double *DY; 
       double *DZ; 
       
       double *node_phi; 
       

       double *phi_Upx; 
       double *phi_Upy; 
       double *phi_Upz; 

	double *node_Vx_star;
	double *node_Vy_star;
	double *node_Vz_star;


FILE *particle_PVFT;








// Start Carreaue 

double *node_NU;
double *node_OMEGA;
double *node_TAU;

double *node_Sxx; 
double *node_Sxy; 
double *node_Sxz; 
double *node_Syx; 
double *node_Syy; 
double *node_Syz; 
double *node_Szx; 
double *node_Szy; 
double *node_Szz; 


double *node_DMag; 

// end Carreaue 





//Squirmer things 

	double *SQUIRMER_Ex; 
	double *SQUIRMER_Ey; 
	double *SQUIRMER_Ez; 

	double *phi_node_squirmer_VxSURF; 
	double *phi_node_squirmer_VySURF; 
	double *phi_node_squirmer_VzSURF; 


//Squirmer end












int main() { 

   // Create the folder before saving or loading files
    mkdir("rerun_data", 0777);
    mkdir("output_data", 0777);
    
    
        // Set up execution configuration
     clock_t start_time = clock();    

    

    block = dim3(NTHREADS_PER_BLOCK);                   // Threads per block in 1D
    grid  = dim3((NDIM + block.x - 1) / block.x);       // Number of blocks in 1D

    allocate_multiple_memory();
    
    set_D3Q19_parameters(); 


    printf("TAU: %0.6f\n", TAU);
    printf("NU: %0.6f\n", NU);
    printf("Rep: %0.6f\n", ReP); 
    printf("LX: %0.6f\n", LX);
    printf("LY: %0.6f\n", LY);
    printf("LZ: %0.6f\n", LZ);
    printf("NX: %d\n", NX);
    printf("NY: %d\n", NY);
    printf("NZ: %d\n", NZ);
    printf("\n");



    initialize_node_variables(); 
    
    initialize_distributions(); 
    
    
   
      
      initialize_node_viscosity();
      
     
    

   #if PARTICLE 
    
    	 initialize_particle_PVFT(); 
    	 
         #if !ENABLE_RERUN_LOAD
   		 write_particle_PVFT();
	 #endif

         
         
         initialize_phi_node_F();

    #endif 



// #################################
// Here you have to check 

// If rerun option is enabled, then load the data from the .txt file 
 
 
 // Particle quantites  need to save and import / load: 
 /*
 particle_Vx 
 particle_Vy
 particle_Vy 
 
 
 particle_Vxm1 
 particle_Vym1
 particle_Vym1  
 

 particle_Wx 
 particle_Wy
 particle_Wy 
 
 particle_Wxm1
 particle_Wym1
 particle_Wzm1
 
 particle_Rx 
 particle_Ry
 particle_Rz
 
node_Vx 
node_Vy
node_Vz

fprop0 ....18


//  ##########################################



int rerun_enabled = 1;  // set to 1 to enable rerun



if (rerun_enabled) {
    particle_Vx = load_particle_Vx_from_file("particle_Vx.txt");
} else {
    particle_Vx = 0.0;  // Initial value
}


*/





// ######################### 

#if ENABLE_RERUN_LOAD
    load_particle_rerun_data(); 
    load_node_data_from_rerun();
#else
    // Write to a text file
    write_multiple_variables_to_files();
#endif

// ######################















    
 
    
        // Main algorithm : Time Loop 
    for (int t = 1; t < NSTEPS; t++) 
    { 
 
      if (t % PRINT_SCREEN_FREQ == 0) 
        {           
            printf("Current Time Step: %d\n", t);
        } 
        
        
        
          
        #if PARTICLE 
            update_particle_translation_velocity();      
	    update_particle_angular_velocity(); 
	   // Squirmer:  
	    calculate_squirmer_orientation();
	    
	    update_particle_position();  
	  //  particle_repulsionForce(); 	    
	    calcuate_DXDY();  
            calculate_phi();  
            // Squirmer:           
            calculate_squirmer_surf_velocity_components() ; 
            
            calculate_phi_Up();  
        #endif 
       
        
        
        
        
        
        
        
        
 
    calculate_equilibrium_distributions(); 
    
    calculate_forcing_term(); 
    
    #if FLUID_RHEOLOGY
    
    calculate_Sij(); 
    calculate_DMag(); 
    calculate_node_mu(); 
    
    #endif
    
    
    
    collision(); 
    
    
    streaming(); 
     
      
    
    
     apply_boundary_conditions();  
     
     
  
        #if PARTICLE         
            calculate_rho_u_v_star(); 
            calculate_phi_node_F(); 
            update_node_V(); 
 	calculate_hydrodynamic_quantites();


        #else   
        
            // calculate_macroscopic_quantities(); 
           
        #endif 
        if (t % DATA_SAVE_FREQ == 0) 
   
        {  
          // Write to a text file
  	  write_multiple_variables_to_files();
        }
        
        
             if (t % MID_PLANE_DATA_SAVE_FREQ == 0) 
   
        {  
          // Write to a text file
  	       write_multiple_mid_plane_variables_to_files(); 
        }
        
        
     #if PARTICLE 
      if (t % PARTICLE_DATA_SAVE_FREQ == 0)
      {
      write_particle_PVFT(); 
      }
     #endif     
        
        
        
 // ############################       
        
        // This below thing u need to write at the end: 
    /*    
         
 particle_Vx 
 particle_Vy
 particle_Vy 
 
 
 particle_Vxm1 
 particle_Vym1
 particle_Vym1  
 

 particle_Wx 
 particle_Wy
 particle_Wy 
 
 particle_Wxm1
 particle_Wym1
 particle_Wzm1
 
 particle_Rx 
 particle_Ry
 particle_Rz
 
node_Vx 
node_Vy
node_Vz
 
node_rho 
 
fprop 

*/



if (ENABLE_RERUN_SAVE  && t == RERUN_SAVE_STEP) {

    write_particle_rerun_data();
    write_node_data_for_rerun();
    
    
    
    
}






        
        
 // ########################       
        
        
        
        
    }
    // Free allocated memory
    
       clock_t end_time = clock();
   
	printf("\nTime elapsed to complete = %lf mins \n ", (double)(end_time - start_time)/CLOCKS_PER_SEC/60);
    
    free_memory(); 
    

    return 0;
}



























