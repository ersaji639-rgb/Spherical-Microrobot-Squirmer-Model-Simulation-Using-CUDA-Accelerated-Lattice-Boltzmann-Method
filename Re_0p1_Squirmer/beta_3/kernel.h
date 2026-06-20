#ifndef KERNEL_H
#define KERNEL_H

//#include "parameter.h"
 
 
extern "C" {
        __global__ void initialize_node_quantites(double *node_Vx,double *node_Vy,double *node_Vz,double *node_rho, int NDIM);
 
              
       
        __global__ void initialize_f(double *f0,double *f1,double *f2,double *f3,double *f4,double *f5,double *f6,double *f7,double *f8,double *f9,double *f10,double *f11,double *f12,double *f13,double *f14,double *f15,double *f16,double *f17,double *f18, int NDIM, double *w); 

         __global__ void initialize_fprop(double *fprop0,double *fprop1,double *fprop2,double *fprop3,double *fprop4,double *fprop5,double *fprop6,double *fprop7,double *fprop8,double *fprop9,double *fprop10,double *fprop11,double *fprop12,double *fprop13,double *fprop14,double *fprop15,double *fprop16,double *fprop17,double *fprop18, int NDIM, double *w); 
         
         __global__ void initialize_feq(double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18, int NDIM, double *w);  
       
       /*
          __global__ void equillibrium_distribution_kernel(double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18,double *node_Vx, double *node_Vy, double *node_Vz,double *node_rho, int NDIM, int *cx, int *cy, int *cz, double *w); 
          */
          __global__ void equilibrium_distribution_kernel(
    double *feq0, double *feq1, double *feq2, double *feq3, double *feq4, double *feq5,
    double *feq6, double *feq7, double *feq8, double *feq9, double *feq10, double *feq11,
    double *feq12, double *feq13, double *feq14, double *feq15, double *feq16, double *feq17,
    double *feq18, double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho,
    int NDIM, int *cx, int *cy, int *cz, double *w);  
       
       
       /*
       
              __global__ void FGuo_kernel( double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
    double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
    double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16, double *FGuo17,
    double *FGuo18, double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho,
    int *cx, int *cy, int *cz, double *w, double POISEUILLE_FORCE_X,int NDIM,double OMEGA);  
       */
             
         __global__ void FGuo_kernel(double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
                             double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
                             double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16,
                             double *FGuo17, double *FGuo18,
                             double *node_Vx, double *node_Vy, double *node_Vz,
                             double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz,
                             int *cx, int *cy, int *cz, double *w,
                             double POISEUILLE_FORCE_X, int NDIM, double *node_OMEGA, int PARTICLE,  double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF);  
       
       
       
       
       
       
       
       
       
       
       
       
          __global__ void collision_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18, double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
    double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
    double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16, double *FGuo17,
    double *FGuo18, int NDIM, double *node_OMEGA);   
       
       
                 __global__ void streaming_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, int NDIM, int *cx, int *cy, int *cz, int NX, int NY, int NZ, int NPOP);   
       
       
       
       
                        __global__ void boundary_condition_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double UTOP, double UBOT, int NDIM,int NX, int NY, int NZ);  
       
       
       
          
                        __global__ void Calculate_macroscopic_kernel(double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double *node_Vx, double *node_Vy, double *node_Vz, int *cx, int *cy, int *cz,int NDIM,double POISEUILLE_FORCE_X);  
       
       
       
       
   // Particle kernel declaration 
  
       
         __global__ void particle_PVFT_initialization_kernel( 
         double *particle_Rx, double *particle_Ry, double *particle_Rz, double *particle_Wx, double *particle_Wy, double *particle_Wz, double *particle_Wxm1, double *particle_Wym1, double *particle_Wzm1,double *particle_Fx, double *particle_Fy, double *particle_Fz,double *particle_Tx, double *particle_Ty, double *particle_Tz,double *particle_Vx, double *particle_Vy, double *particle_Vz,double *particle_Vxm1, double *particle_Vym1, double *particle_Vzm1,double particle_Rx0, double particle_Ry0, double particle_Rz0,double particle_Vx0, double particle_Vy0, double particle_Vz0,double particle_Wx0, double particle_Wy0, double particle_Wz0,double particle_Fx0,double particle_Fy0, double particle_Fz0,double particle_Tx0, double particle_Ty0, double particle_Tz0,double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez,double SQUIRMER_Ex0, double SQUIRMER_Ey0, double SQUIRMER_Ez0); 
       
       
       
       
       
       
      __global__ void initialize_phi_node_F_kernel(double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz, int NDIM); 
       
       
       __global__ void update_particle_translation_velocity_kernel(
    double *particle_Fx, double *particle_Fy, double *particle_Fz,
    double *particle_Fx_addedMass, double *particle_Fy_addedMass, double *particle_Fz_addedMass,
    double particle_MASS, double *particle_Vxm1,  double *particle_Vym1,  double *particle_Vzm1,
    double *particle_Vx, double *particle_Vy, double *particle_Vz, 
    double particle_MASS_INV, int N_particles);  
       
       __global__ void update_particle_angular_velocity_kernel(
    double *particle_Tx, double *particle_Ty, double *particle_Tz,
    double *particle_Tx_addedMass, double *particle_Ty_addedMass, double *particle_Tz_addedMass, 
    double *particle_Wx, double *particle_Wy, double *particle_Wz, 
    double *particle_Wxm1, double *particle_Wym1, double *particle_Wzm1,  
    int N_particles, double particle_MOI, double particle_MOI_INV); 
       
       
       
       
       __global__ void update_particle_position_kernel(
    double *particle_Rx, double *particle_Ry, double *particle_Rz, 
    double *particle_Vx, double *particle_Vy, double *particle_Vz, 
    double *particle_Vxm1, double *particle_Vym1, double *particle_Vzm1, 
    double LX, double LY, int N_particles);  
       
       
       
       
       __global__ void particle_repulsionForce_kernel(
    double *particle_Fz_repulsion, double *particle_Rz, double *particle_Vz, 
    double particle_MASS, double particle_MASS_INV, int N_particles, 
    double RADIUS, double LZ); 
       
__global__ void calculate_DXDY_kernel(
    double *DX, double *DY, double *DZ,
    double *particle_Rx, double *particle_Ry, double *particle_Rz,
    int NX, int NY, int NZ, double LX, double LY); 
    
    
    __global__ void calculate_phi_kernel(
    double *DX, double *DY, double *DZ,
    double *node_phi, double RADIUS, double psi,
    int NX, int NY, int NZ, double PI); 
       
       __global__ void calculate_phi_Up_kernel(
    double *phi_Upx, double *phi_Upy, double *phi_Upz,
    double *node_phi, double *DX, double *DY, double *DZ,
    double *particle_Vx, double *particle_Vy, double *particle_Vz,
    double *particle_Wx, double *particle_Wy, double *particle_Wz,
    int NX, int NY, int NZ, double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF);
       
       
                               __global__ void calculate_rho_u_v_star_kernel(double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double *node_Vx_star, double *node_Vy_star, double *node_Vz_star, int *cx, int *cy, int *cz,int NDIM, double POISEUILLE_FORCE_X); 

       __global__ void  calculate_phi_node_F_kernel(double *phi_node_Fx,double *phi_node_Fy,double *phi_node_Fz, double *node_rho, double *phi_Upx, double *phi_Upy, double *phi_Upz,double *node_phi, double *node_Vx_star,double *node_Vy_star,double *node_Vz_star, int NDIM); 
       
    
    
   __global__ void update_node_V_kernel(double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho, double *node_Vx_star, double *node_Vy_star, double *node_Vz_star,double *phi_node_Fx,double *phi_node_Fy, double *phi_node_Fz,  int NDIM);  
    
    
    
    
__global__ void calculate_hydrodynamic_quantites_kernel(double *particle_Fx, double *particle_Fy, double *particle_Fz,
                                                         double *particle_Tx, double *particle_Ty, double *particle_Tz,
                                                         double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz,
                                                         double *DX, double *DY, double *DZ, double RADIUS, double psi, 
                                                         int NX, int NY, int NZ);  
    
    
    
    // Start carreaue 
   
    
            __global__ void initialize_node_VISCOSITY(double *node_OMEGA, double *node_TAU, double *node_NU, double TAU,double OMEGA, double NU,  int NDIM);
    
    
__global__ void calculate_Sij_kernel(
    double *feq0, double *feq1, double *feq2, double *feq3, double *feq4, double *feq5, 
    double *feq6, double *feq7, double *feq8, double *feq9, double *feq10, double *feq11, 
    double *feq12, double *feq13, double *feq14, double *feq15, double *feq16, double *feq17, 
    double *feq18,
    double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, 
    double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, 
    double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, 
    double *fprop15, double *fprop16, double *fprop17, double *fprop18,
    int NDIM, int *cx, int *cy, int *cz, double *node_Sxx, double *node_Sxy, double *node_Sxz, double *node_Syx,double *node_Syy,
    double *node_Syz,double *node_Szx, double *node_Szy, double *node_Szz, double *node_TAU
);






__global__ void calculate_DMag_kernel(double *node_DMag, double *node_Sxx, double *node_Sxy, double *node_Sxz, 
                                       double *node_Syx, double *node_Syy, double *node_Syz, double *node_Szx, 
                                       double *node_Szy, double *node_Szz, int NDIM); 
                                       
  __global__ void calculate_node_mu_kernel(double NU_0, double NU_INF, double LAMBDA, double INDEX_A, double POWERLAW_INDEX, 
                                   double *node_DMag, double *node_NU, double *node_OMEGA, double *node_TAU, int NDIM); 
    
  
    // End carreaue 
    
    
    
   // Squirmer part: 
   
     __global__ void calculate_squirmer_orientation_kernel(double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez, double *particle_Wx, double *particle_Wy, double *particle_Wz); 
   
   
   
__global__ void calculate_squirmer_surf_velocity_components_kernel(double *node_phi, double *DX, double *DY, double *DZ, 
                                             double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez, 
                                             double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF,  
                                             double SQUIRMER_B1, double SQUIRMER_BETA, double m, double RADIUS, int NDIM); 
   
   
   // End Squirmer paer:  
    
       

}

#endif

