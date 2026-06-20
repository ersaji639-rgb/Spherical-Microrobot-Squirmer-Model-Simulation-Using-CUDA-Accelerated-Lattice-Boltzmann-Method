/***Defining the input parameters***/ 
#define PI 3.1415926535897932 


#define PARTICLE 1   /***NOTE: 1 => With Particle 
		               0 => Without Particle ***/  

#define BOUNDARY 1   /***NOTE: 1 => Bounce-Back
		               0 => Zou-He***/  

#define CASE 0       /***NOTE: 1 => SHEAR FLOW
		               0 => POISEUILLE FLOW***/  
		               
		               
#define FLUID_RHEOLOGY 1  /***NOTE: 1 => Carreaue  
		               0 => Newtonian***/ 


#define NPOP (19)
#define LY (150.0)  
#define LX (300.0) 
#define LZ (150.0)     
#define NU (0.1)
#define TAU ((6.0*NU + 1)/2.0)
#define OMEGA (1.0/TAU) 
#define ReP (0.1)
//#define SHEAR_RATE (0.001)
//#define ReC (10.0)
//#define UMAX ((ReC*NU)/LY)
#define UMAX (0.0)
#define UTOP (+UMAX*0.0) 
#define UBOT (-UMAX*0.0) 
#define POISEUILLE_FORCE_X  0.0*((8.0*NU*UMAX)/((LZ)*(LZ)))



#define NX ((int)LX) 
#define NY ((int)LY) 
#define NDIM (NX * NY * NZ)  

#define N_particles 1

#if BOUNDARY  
	#define NZ ((int)LZ) // MID-GRID BB 
#else 
	#define NZ ((int)LZ + 1) // ZOU- HE 
#endif 


#if FLUID_RHEOLOGY
	/* Carreaue Fluid part*/
	#define POWERLAW_INDEX (0.25)
	#define NU_0 (NU)
	#define NU_INF (0.05) 
	#define CARREAUE_NUM (0.0)
	#define LAMBDA (0.0) // CARREAUE_NUM*LZ/UMAX
	#define INDEX_A (2.0)
/*End Carreau fluid*/
#endif 






// Squirmer Parameters Start 
#define SQUIRMER_B1 (1.0*0.001)
#define SQUIRMER_BETA (3.0)

#define SQUIRMER_Ex0 cos(0.0*PI)
#define SQUIRMER_Ey0 0.0
#define SQUIRMER_Ez0 sin(0.0*PI)
#define m (5.0)




// Squirmer Parameters End


// PARTICLE VARIABLES 
#if PARTICLE 
        #define RADIUS (15.0)
        #define psi    (2.0)	
	#define particle_Rx0 (LX/2.0)   
	#define particle_Ry0 (LY/2.0)  
	#define particle_Rz0 (0.5*LZ)  
	#define particle_Vx0 (0.0)
	#define particle_Vy0 (0.0)
	#define particle_Vz0 (0.0)
	#define particle_Wx0 (0.0) 
	#define particle_Wy0 (0.0) 
	#define particle_Wz0 (0.0) 
	#define particle_Fx0 (0.0) 
	#define particle_Fy0 (0.0) 
	#define particle_Fz0 (0.0) 
	#define particle_Tx0 (0.0) 
	#define particle_Ty0 (0.0) 
	#define particle_Tz0 (0.0) 
	
	#define particle_MASS ((4.0/3.0)*PI*RADIUS*RADIUS*RADIUS)
	#define particle_MASS_INV (1.0/particle_MASS)
	#define particle_MOI ((2.0/5.0)*particle_MASS*RADIUS*RADIUS)
	#define particle_MOI_INV (1.0/particle_MOI)

#endif 

#define ENABLE_RERUN_LOAD 0
#define ENABLE_RERUN_SAVE 0

#define RERUN_SAVE_STEP 1000000


#define NSTEPS 1000001    // 450000
#define DATA_SAVE_FREQ 400000
#define PRINT_SCREEN_FREQ  50 
#define PARTICLE_DATA_SAVE_FREQ 1
#define MID_PLANE_DATA_SAVE_FREQ 100000

#define NTHREADS_PER_BLOCK 256
