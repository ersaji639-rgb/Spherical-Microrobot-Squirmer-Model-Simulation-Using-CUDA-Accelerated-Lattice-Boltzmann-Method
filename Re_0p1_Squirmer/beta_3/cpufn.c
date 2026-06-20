#include "main.h"
#include "parameter.h"  // Ensure NXYZ is accessible here

// Function to allocate memory for any variable
void allocate_memory(double **var) {
    // Allocate Unified memory for NXYZ
    cudaMallocManaged(var, NDIM * sizeof(double)); 
}






// Function to allocate memory for multiple variables (node_Vx, node_Vy, node_Vz)
void allocate_multiple_memory() {
   
   
    cudaMallocManaged(&cx, NPOP * sizeof(double)); 
    cudaMallocManaged(&cy, NPOP * sizeof(double)); 
    cudaMallocManaged(&cz, NPOP * sizeof(double)); 
    cudaMallocManaged(&w,  NPOP * sizeof(double)); 

   
   
   
   
    allocate_memory(&node_Vx);
    allocate_memory(&node_Vy);
    allocate_memory(&node_Vz);
    allocate_memory(&node_rho);
    
    
    
    
     allocate_memory(&f0);
     allocate_memory(&f1);
     allocate_memory(&f2);
     allocate_memory(&f3);
     allocate_memory(&f4);
     allocate_memory(&f5);
     allocate_memory(&f6);
     allocate_memory(&f7);
     allocate_memory(&f8);
     allocate_memory(&f9);
     allocate_memory(&f10);
     allocate_memory(&f11);
     allocate_memory(&f12);
     allocate_memory(&f13);
     allocate_memory(&f14);
     allocate_memory(&f15);
     allocate_memory(&f16);
     allocate_memory(&f17);
     allocate_memory(&f18);
  
     
     allocate_memory(&feq0);
     allocate_memory(&feq1);
     allocate_memory(&feq2);
     allocate_memory(&feq3);
     allocate_memory(&feq4);
     allocate_memory(&feq5);
     allocate_memory(&feq6);
     allocate_memory(&feq7);
     allocate_memory(&feq8);
     allocate_memory(&feq9);
     allocate_memory(&feq10);
     allocate_memory(&feq11);
     allocate_memory(&feq12);
     allocate_memory(&feq13);
     allocate_memory(&feq14);
     allocate_memory(&feq15);
     allocate_memory(&feq16);
     allocate_memory(&feq17);
     allocate_memory(&feq18);
  
     
     
     allocate_memory(&fprop0);
     allocate_memory(&fprop1);
     allocate_memory(&fprop2);
     allocate_memory(&fprop3);
     allocate_memory(&fprop4);
     allocate_memory(&fprop5);
     allocate_memory(&fprop6);
     allocate_memory(&fprop7);
     allocate_memory(&fprop8);
     allocate_memory(&fprop9);
     allocate_memory(&fprop10);
     allocate_memory(&fprop11);
     allocate_memory(&fprop12);
     allocate_memory(&fprop13);
     allocate_memory(&fprop14);
     allocate_memory(&fprop15);
     allocate_memory(&fprop16);
     allocate_memory(&fprop17);
     allocate_memory(&fprop18);
  
     
     
     
     allocate_memory(&FGuo0);
     allocate_memory(&FGuo1);
     allocate_memory(&FGuo2);
     allocate_memory(&FGuo3);
     allocate_memory(&FGuo4);
     allocate_memory(&FGuo5);
     allocate_memory(&FGuo6);
     allocate_memory(&FGuo7);
     allocate_memory(&FGuo8);
     allocate_memory(&FGuo9);
     allocate_memory(&FGuo10);
     allocate_memory(&FGuo11);
     allocate_memory(&FGuo12);
     allocate_memory(&FGuo13);
     allocate_memory(&FGuo14);
     allocate_memory(&FGuo15);
     allocate_memory(&FGuo16);
     allocate_memory(&FGuo17);
     allocate_memory(&FGuo18);




     
     
     
     
     
     // Particle variables memory allocation  
     cudaMallocManaged(&particle_Rx,  sizeof(double));
     cudaMallocManaged(&particle_Ry,  sizeof(double));
     cudaMallocManaged(&particle_Rz,  sizeof(double));

     cudaMallocManaged(&particle_Wx,  sizeof(double));
     cudaMallocManaged(&particle_Wy,  sizeof(double));
     cudaMallocManaged(&particle_Wz,  sizeof(double));
     
     cudaMallocManaged(&particle_Wxm1,  sizeof(double));
     cudaMallocManaged(&particle_Wym1,  sizeof(double));
     cudaMallocManaged(&particle_Wzm1,  sizeof(double));
     
     cudaMallocManaged(&particle_Fx,  sizeof(double));
     cudaMallocManaged(&particle_Fy,  sizeof(double));
     cudaMallocManaged(&particle_Fz,  sizeof(double));
     
     cudaMallocManaged(&particle_Tx,  sizeof(double));
     cudaMallocManaged(&particle_Ty,  sizeof(double));
     cudaMallocManaged(&particle_Tz,  sizeof(double));
     
     cudaMallocManaged(&particle_Vx,  sizeof(double));
     cudaMallocManaged(&particle_Vy,  sizeof(double));
     cudaMallocManaged(&particle_Vz,  sizeof(double));
     
     cudaMallocManaged(&particle_Vxm1,  sizeof(double));
     cudaMallocManaged(&particle_Vym1,  sizeof(double));
     cudaMallocManaged(&particle_Vzm1,  sizeof(double)); 
     
     cudaMallocManaged(&particle_Fx_addedMass,  sizeof(double));
     cudaMallocManaged(&particle_Fy_addedMass,  sizeof(double));
     cudaMallocManaged(&particle_Fz_addedMass,  sizeof(double));
     
     cudaMallocManaged(&particle_Tx_addedMass,  sizeof(double));
     cudaMallocManaged(&particle_Ty_addedMass,  sizeof(double));
     cudaMallocManaged(&particle_Tz_addedMass,  sizeof(double));
     
     cudaMallocManaged(&particle_Fz_repulsion,  sizeof(double));
     
     
     
     
     
       allocate_memory(&phi_node_Fx);
       allocate_memory(&phi_node_Fy);
       allocate_memory(&phi_node_Fz);
       
         allocate_memory(&DX);
         allocate_memory(&DY);
         allocate_memory(&DZ);
     
     
     
         allocate_memory(&node_phi);
            
        allocate_memory(&phi_Upx);
        allocate_memory(&phi_Upy);
        allocate_memory(&phi_Upz);

        allocate_memory(&node_Vx_star);
	allocate_memory(&node_Vy_star);
	allocate_memory(&node_Vz_star);
     
     
     
     // Start Carreaue 
     
     allocate_memory(&node_NU);
     allocate_memory(&node_TAU);
     allocate_memory(&node_OMEGA); 
     
     allocate_memory(&node_Sxx); 
     allocate_memory(&node_Sxy); 
     allocate_memory(&node_Sxz); 
     allocate_memory(&node_Syx); 
     allocate_memory(&node_Syy);
     allocate_memory(&node_Syz); 
     allocate_memory(&node_Szx); 
     allocate_memory(&node_Szy); 
     allocate_memory(&node_Szz); 
  
     allocate_memory(&node_DMag); 
     
     // End Carreaue 
     
     
     
     //Squirmer things
     
      cudaMallocManaged(&SQUIRMER_Ex,  sizeof(double));
      cudaMallocManaged(&SQUIRMER_Ey,  sizeof(double));
      cudaMallocManaged(&SQUIRMER_Ez,  sizeof(double));
     
     
      allocate_memory(&phi_node_squirmer_VxSURF);
      allocate_memory(&phi_node_squirmer_VySURF);
      allocate_memory(&phi_node_squirmer_VzSURF);
     
     
     // End Squirmer 
     
     
     
     
     
}

void set_D3Q19_parameters() 
{

    // Initialize w array
    w[0]  = 1.0/3.0; 
    w[1]  = 1.0/18.0; 
    w[2]  = 1.0/18.0; 
    w[3]  = 1.0/18.0; 
    w[4]  = 1.0/18.0; 
    w[5]  = 1.0/18.0; 
    w[6]  = 1.0/18.0; 
    w[7]  = 1.0/36.0; 
    w[8]  = 1.0/36.0; 
    w[9]  = 1.0/36.0; 
    w[10] = 1.0/36.0; 
    w[11] = 1.0/36.0; 
    w[12] = 1.0/36.0; 
    w[13] = 1.0/36.0; 
    w[14] = 1.0/36.0; 
    w[15] = 1.0/36.0; 
    w[16] = 1.0/36.0; 
    w[17] = 1.0/36.0; 
    w[18] = 1.0/36.0; 



// distribution directions
int dummy1[] = { 0,   1,  -1,  0,   0,   0,   0,   1,   1,   1,   1,  -1,  -1,  -1,  -1,   0,   0,   0,   0};
int dummy2[] = { 0,   0,   0,  1,  -1,   0,   0,   1,  -1,   0,   0,   1,  -1,   0,   0,   1,   1,  -1,  -1};
int dummy3[] = { 0,   0,   0,  0,   0,   1,  -1,   0,   0,   1,  -1,   0,   0,   1,  -1,   1,  -1,   1,  -1}; 

        for (int i = 0; i < NPOP; i++)
	{
		cx[i] = dummy1[i]; 
		cy[i] = dummy2[i]; 
		cz[i] = dummy3[i]; 
	}    
      
}



// Function to write variable data to a text file
void write_variable_to_file(double *var, const char *filename) {
    FILE *file = fopen(filename, "a");
    if (file == NULL) {
        printf("Error: Could not open file for writing.\n");
        return;
    }

    for (int i = 0; i < NDIM; ++i) {
        fprintf(file, "%f\n", var[i]);
    }

    fclose(file);
}


// Function to write multiple variables (node_Vx, node_Vy, node_Vz) 
void write_multiple_variables_to_files() {
    write_variable_to_file(node_Vx, "output_data/node_Vx_output.txt");
    write_variable_to_file(node_Vy, "output_data/node_Vy_output.txt"); 
    write_variable_to_file(node_Vz, "output_data/node_Vz_output.txt");
    write_variable_to_file(node_rho, "output_data/node_rho_output.txt");
     write_variable_to_file(node_OMEGA, "output_data/node_OMEGA_output.txt");
    /*
    write_variable_to_file(f0, "f0.txt");
    write_variable_to_file(f1, "f1.txt");
    write_variable_to_file(f2, "f2.txt");
    write_variable_to_file(f3, "f3.txt");
    write_variable_to_file(f4, "f4.txt");
    write_variable_to_file(f5, "f5.txt");
    write_variable_to_file(f6, "f6.txt");
    write_variable_to_file(f7, "f7.txt");
    write_variable_to_file(f8, "f8.txt");
    write_variable_to_file(f9, "f9.txt");
    write_variable_to_file(f10, "f10.txt");
    write_variable_to_file(f11, "f11.txt");
    write_variable_to_file(f12, "f12.txt");
    write_variable_to_file(f13, "f13.txt");
    write_variable_to_file(f14, "f14.txt");
    write_variable_to_file(f15, "f15.txt");
    write_variable_to_file(f16, "f16.txt");
    write_variable_to_file(f17, "f17.txt");
    write_variable_to_file(f18, "f18.txt"); 
    
    
    write_variable_to_file(fprop0, "fprop0.txt");
    write_variable_to_file(fprop1, "fprop1.txt");
    write_variable_to_file(fprop2, "fprop2.txt");
    write_variable_to_file(fprop3, "fprop3.txt");
    write_variable_to_file(fprop4, "fprop4.txt");
    write_variable_to_file(fprop5, "fprop5.txt");
    write_variable_to_file(fprop6, "fprop6.txt");
    write_variable_to_file(fprop7, "fprop7.txt");
    write_variable_to_file(fprop8, "fprop8.txt");
    write_variable_to_file(fprop9, "fprop9.txt");
    write_variable_to_file(fprop10, "fprop10.txt");
    write_variable_to_file(fprop11, "fprop11.txt");
    write_variable_to_file(fprop12, "fprop12.txt");
    write_variable_to_file(fprop13, "fprop13.txt");
    write_variable_to_file(fprop14, "fprop14.txt");
    write_variable_to_file(fprop15, "fprop15.txt");
    write_variable_to_file(fprop16, "fprop16.txt");
    write_variable_to_file(fprop17, "fprop17.txt");
    write_variable_to_file(fprop18, "fprop18.txt"); 
    
    
    write_variable_to_file(feq0, "feq0.txt");
    write_variable_to_file(feq1, "feq1.txt");
    write_variable_to_file(feq2, "feq2.txt");
    write_variable_to_file(feq3, "feq3.txt");
    write_variable_to_file(feq4, "feq4.txt");
    write_variable_to_file(feq5, "feq5.txt");
    write_variable_to_file(feq6, "feq6.txt");
    write_variable_to_file(feq7, "feq7.txt");
    write_variable_to_file(feq8, "feq8.txt");
    write_variable_to_file(feq9, "feq9.txt");
    write_variable_to_file(feq10, "feq10.txt");
    write_variable_to_file(feq11, "feq11.txt");
    write_variable_to_file(feq12, "feq12.txt");
    write_variable_to_file(feq13, "feq13.txt");
    write_variable_to_file(feq14, "feq14.txt");
    write_variable_to_file(feq15, "feq15.txt");
    write_variable_to_file(feq16, "feq16.txt");
    write_variable_to_file(feq17, "feq17.txt");
    write_variable_to_file(feq18, "feq18.txt");
    
    write_variable_to_file(phi_node_Fx, "phi_node_Fx.txt");
    write_variable_to_file(phi_node_Fy, "phi_node_Fy.txt");
    write_variable_to_file(phi_node_Fz, "phi_node_Fz.txt");
    */
    

}


// Function to write variable data to a text file (from the mid-plane j = NY/2 for all i and k)
void write_mid_plane_data_to_file(double *var, const char *filename) { //, int NX, int NY, int NZ
    FILE *file = fopen(filename, "a");
    if (file == NULL) {
        printf("Error: Could not open file for writing.\n");
        return;
    }

   
    int mid_j = NY / 2;

   
    for (int k = 0; k < NZ; ++k) {
        for (int i = 0; i < NX; ++i) {
            // Compute the 1D index for (i, mid_j, k)
            int index = i + mid_j * NX + k * NX * NY;

      
            fprintf(file, "%0.10f\n", var[index]);
            

        }
    }

    fclose(file);
}


void write_multiple_mid_plane_variables_to_files() { //int NX, int NY, int NZ

   write_mid_plane_data_to_file(node_OMEGA, "output_data/node_OMEGA_mid_plane_output.txt");   
    write_mid_plane_data_to_file(node_Vx, "output_data/node_Vx_mid_plane_output.txt");
   // write_mid_plane_data_to_file(node_Vy, "output_data/node_Vy_mid_plane_output.txt");
    write_mid_plane_data_to_file(node_Vz, "output_data/node_Vz_mid_plane_output.txt");
    
    write_mid_plane_data_to_file(node_DMag, "output_data/node_DMag_mid_plane_output.txt");
    
}





















void initialize_node_variables()
{
    // Initialize node_Vx
    initialize_node_quantites<<<grid, block>>>(node_Vx,node_Vy,node_Vz,node_rho, NDIM);

cudaDeviceSynchronize();
}








void initialize_distributions()
{
  initialize_f<<<grid, block>>>(f0,f1,f2,f3,f4,f5,f6,f7,f8,f9,f10,f11,f12,f13,f14,f15,f16,f17,f18, NDIM,w);  //
  cudaDeviceSynchronize();
  
  initialize_fprop<<<grid, block>>>(fprop0,fprop1,fprop2,fprop3,fprop4,fprop5,fprop6,fprop7,fprop8,fprop9,fprop10,fprop11,fprop12,fprop13,fprop14,fprop15,fprop16,fprop17,fprop18, NDIM,w);  //
  cudaDeviceSynchronize(); 
  
  initialize_feq<<<grid, block>>>(feq0,feq1,feq2,feq3,feq4,feq5,feq6,feq7,feq8,feq9,feq10,feq11,feq12,feq13,feq14,feq15,feq16,feq17,feq18, NDIM,w);  //
  cudaDeviceSynchronize();
} 



void calculate_equilibrium_distributions()
{

	equilibrium_distribution_kernel<<<grid, block>>>(feq0, feq1, feq2, feq3, feq4, feq5, feq6, feq7, feq8, feq9, feq10, feq11, feq12, feq13, feq14, feq15, feq16, feq17, feq18, node_Vx, node_Vy, node_Vz, node_rho, NDIM, cx, cy, cz, w);

 cudaDeviceSynchronize();

}




 void calculate_forcing_term()
 {
 /*
        FGuo_kernel<<<grid, block>>>(FGuo0, FGuo1, FGuo2, FGuo3, FGuo4, FGuo5,
    FGuo6, FGuo7, FGuo8, FGuo9, FGuo10, FGuo11,
    FGuo12, FGuo13, FGuo14, FGuo15, FGuo16, FGuo17,
    FGuo18,node_Vx, node_Vy, node_Vz, node_rho, cx, cy, cz, w, POISEUILLE_FORCE_X, NDIM, OMEGA); 
*/

         FGuo_kernel<<<grid, block>>>(FGuo0, FGuo1, FGuo2, FGuo3, FGuo4, FGuo5,
    FGuo6, FGuo7, FGuo8, FGuo9, FGuo10, FGuo11,
    FGuo12, FGuo13, FGuo14, FGuo15, FGuo16, FGuo17,
    FGuo18,node_Vx, node_Vy, node_Vz,
                             phi_node_Fx,phi_node_Fy, phi_node_Fz,
                             cx, cy, cz, w,
                           POISEUILLE_FORCE_X, NDIM, node_OMEGA, PARTICLE, phi_node_squirmer_VxSURF, phi_node_squirmer_VySURF, phi_node_squirmer_VzSURF);


  cudaDeviceSynchronize();
 
 }



 void collision()
 {
 
	 collision_kernel<<<grid, block>>>(f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, fprop0, fprop1, fprop2, fprop3, fprop4, fprop5, fprop6, fprop7, fprop8, 	fprop9, fprop10, fprop11, fprop12, fprop13, fprop14, fprop15, fprop16,fprop17,fprop18,feq0, feq1, feq2, feq3, feq4, feq5, feq6, feq7, feq8, feq9, feq10, feq11, feq12, feq13, feq14, feq15, feq16, feq17, feq18,FGuo0, FGuo1, FGuo2, FGuo3, FGuo4, FGuo5,
    FGuo6, FGuo7, FGuo8, FGuo9, FGuo10, FGuo11,
    FGuo12, FGuo13, FGuo14, FGuo15, FGuo16, FGuo17,
    FGuo18, NDIM, node_OMEGA); 
 cudaDeviceSynchronize();
 
 }


void streaming()
{
	streaming_kernel<<<grid, block>>>(f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, fprop0, fprop1, fprop2, fprop3, fprop4, fprop5, fprop6, fprop7, fprop8, fprop9, fprop10, fprop11, fprop12, fprop13, fprop14, fprop15, fprop16, fprop17, fprop18, NDIM, cx, cy, cz, NX, NY, NZ, NPOP); 
cudaDeviceSynchronize();

}

void apply_boundary_conditions()
{
 boundary_condition_kernel<<<grid, block>>>(f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, fprop0, fprop1, fprop2, fprop3, fprop4, fprop5, fprop6, fprop7, fprop8, fprop9, fprop10, fprop11, fprop12, fprop13, fprop14, fprop15, fprop16, fprop17, fprop18, node_rho, UTOP, UBOT, NDIM, NX, NY, NZ); 

cudaDeviceSynchronize();
}  


void calculate_macroscopic_quantities()
{
   Calculate_macroscopic_kernel<<<grid, block>>>(fprop0, fprop1, fprop2, fprop3, fprop4, fprop5, fprop6, fprop7, fprop8, fprop9, fprop10, fprop11, fprop12, fprop13, fprop14, fprop15, fprop16, fprop17, fprop18, node_rho, node_Vx, node_Vy, node_Vz, cx, cy, cz,NDIM,POISEUILLE_FORCE_X); 
cudaDeviceSynchronize();
}






// Particle 
void initialize_particle_PVFT()
{
         particle_PVFT_initialization_kernel<<<grid, block>>>( 
        particle_Rx, particle_Ry, particle_Rz, particle_Wx, particle_Wy, particle_Wz, particle_Wxm1, particle_Wym1, particle_Wzm1, particle_Fx, particle_Fy, particle_Fz,particle_Tx, particle_Ty, particle_Tz, particle_Vx, particle_Vy, particle_Vz, particle_Vxm1, particle_Vym1, particle_Vzm1, particle_Rx0, particle_Ry0, particle_Rz0, particle_Vx0, particle_Vy0,  particle_Vz0,   particle_Wx0, particle_Wy0, particle_Wz0,  particle_Fx0, particle_Fy0,  particle_Fz0,  particle_Tx0,  particle_Ty0,  particle_Tz0, SQUIRMER_Ex, SQUIRMER_Ey, SQUIRMER_Ez, SQUIRMER_Ex0, SQUIRMER_Ey0, SQUIRMER_Ez0); 
cudaDeviceSynchronize();


}


void initialize_phi_node_F()
{

	initialize_phi_node_F_kernel<<<grid, block>>>(phi_node_Fx, phi_node_Fy, phi_node_Fz, NDIM); 
cudaDeviceSynchronize();
}


    

void update_particle_translation_velocity()
{

  update_particle_translation_velocity_kernel<<<grid, block>>>(
   particle_Fx, particle_Fy, particle_Fz,
    particle_Fx_addedMass, particle_Fy_addedMass, particle_Fz_addedMass,
     particle_MASS, particle_Vxm1,  particle_Vym1,  particle_Vzm1,
    particle_Vx,particle_Vy, particle_Vz, 
    particle_MASS_INV,  N_particles); 
cudaDeviceSynchronize();
}   

void update_particle_angular_velocity() 
{
	update_particle_angular_velocity_kernel<<<grid, block>>>(
    particle_Tx, particle_Ty, particle_Tz,
    particle_Tx_addedMass, particle_Ty_addedMass, particle_Tz_addedMass, 
    particle_Wx, particle_Wy,particle_Wz, 
    particle_Wxm1, particle_Wym1, particle_Wzm1,  
    N_particles, particle_MOI, particle_MOI_INV); 
cudaDeviceSynchronize();
}

void update_particle_position() 
{

update_particle_position_kernel<<<grid, block>>>(
    particle_Rx, particle_Ry, particle_Rz, 
    particle_Vx, particle_Vy, particle_Vz, 
    particle_Vxm1, particle_Vym1, particle_Vzm1, 
     LX,  LY, N_particles);  
cudaDeviceSynchronize();
}

void particle_repulsionForce()
{

particle_repulsionForce_kernel<<<grid, block>>>(
    particle_Fz_repulsion, particle_Rz, particle_Vz, 
    particle_MASS, particle_MASS_INV, N_particles, 
    RADIUS, LZ); 
cudaDeviceSynchronize();
}


void calcuate_DXDY()
{
calculate_DXDY_kernel<<<grid, block>>>(DX, DY, DZ, particle_Rx, particle_Ry, particle_Rz,NX, NY, NZ, LX, LY); 


cudaDeviceSynchronize();
}


void calculate_phi()
{
calculate_phi_kernel<<<grid, block>>>( DX, DY, DZ, node_phi, RADIUS, psi, NX, NY, NZ,PI); 
cudaDeviceSynchronize();
}


void calculate_phi_Up()
{
calculate_phi_Up_kernel<<<grid, block>>>(
    phi_Upx, phi_Upy, phi_Upz,
    node_phi, DX, DY, DZ,
    particle_Vx, particle_Vy,particle_Vz,
    particle_Wx, particle_Wy, particle_Wz, NX, NY, NZ, phi_node_squirmer_VxSURF, phi_node_squirmer_VySURF, phi_node_squirmer_VzSURF); 
cudaDeviceSynchronize();
}


void calculate_rho_u_v_star()
{

calculate_rho_u_v_star_kernel<<<grid, block>>>(fprop0, fprop1, fprop2, fprop3,fprop4, fprop5, fprop6, fprop7, fprop8, fprop9,fprop10,fprop11,fprop12,fprop13,fprop14,fprop15, fprop16, fprop17, fprop18,node_rho, node_Vx_star, node_Vy_star, node_Vz_star, cx, cy, cz, NDIM, POISEUILLE_FORCE_X);
cudaDeviceSynchronize();
} 



void calculate_phi_node_F()
 {
 calculate_phi_node_F_kernel<<<grid, block>>>(phi_node_Fx, phi_node_Fy, phi_node_Fz, node_rho, phi_Upx, phi_Upy, phi_Upz, node_phi, node_Vx_star, node_Vy_star, node_Vz_star, NDIM); 
cudaDeviceSynchronize();
 } 


void update_node_V()
{

update_node_V_kernel<<<grid, block>>>(node_Vx, node_Vy, node_Vz, node_rho,node_Vx_star, node_Vy_star, node_Vz_star,phi_node_Fx,phi_node_Fy, phi_node_Fz, NDIM); 
cudaDeviceSynchronize();


}


void  calculate_hydrodynamic_quantites()
{
calculate_hydrodynamic_quantites_kernel<<<grid, block>>>(particle_Fx, particle_Fy, particle_Fz, particle_Tx, particle_Ty, particle_Tz, phi_node_Fx, phi_node_Fy, phi_node_Fz,
DX, DY, DZ, RADIUS, psi, NX, NY, NZ); 
cudaDeviceSynchronize();
}


void write_particle_PVFT()
{
    FILE *particle_PVFT;
    particle_PVFT = fopen("output_data/particle_PVFT.txt", "a");

    // Dereference the pointer variables (add * before each)
fprintf(particle_PVFT, 
    "%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\t%0.10f\n",
    *particle_Rx, *particle_Ry, *particle_Rz, *particle_Vx, *particle_Vy, *particle_Vz, *particle_Wx, *particle_Wy, 
    *particle_Wz, *particle_Fx, *particle_Fy, *particle_Fz, *particle_Tx, *particle_Ty, *particle_Tz,*SQUIRMER_Ex,*SQUIRMER_Ey,*SQUIRMER_Ez);


    fclose(particle_PVFT);
}




// Carreaue

void initialize_node_viscosity()
{
initialize_node_VISCOSITY<<<grid, block>>>(node_OMEGA, node_TAU, node_NU, TAU, OMEGA, NU, NDIM); 
cudaDeviceSynchronize();
}
 
void calculate_Sij()
{
calculate_Sij_kernel<<<grid, block>>>(
   feq0, feq1, feq2, feq3, feq4, feq5, feq6, feq7, feq8, feq9, feq10, feq11, feq12, feq13, feq14, feq15, feq16, feq17, feq18,
   fprop0, fprop1, fprop2, fprop3,fprop4, fprop5, fprop6, fprop7, fprop8, fprop9,fprop10,fprop11,fprop12,fprop13,fprop14,fprop15, fprop16, fprop17, fprop18,
    NDIM, cx, cy, cz, node_Sxx, node_Sxy, node_Sxz, node_Syx, node_Syy,
    node_Syz, node_Szx, node_Szy, node_Szz, node_TAU );

cudaDeviceSynchronize();
}


void calculate_DMag()
{
calculate_DMag_kernel<<<grid, block>>>(node_DMag, node_Sxx, node_Sxy, node_Sxz, node_Syx, node_Syy, node_Syz, node_Szx, node_Szy, node_Szz, NDIM);
cudaDeviceSynchronize();
}



void calculate_node_mu()
{
calculate_node_mu_kernel<<<grid, block>>>(NU_0, NU_INF, LAMBDA, INDEX_A, POWERLAW_INDEX, 
                                  node_DMag, node_NU,node_OMEGA, node_TAU, NDIM); 
cudaDeviceSynchronize();
}




 
// End Carreaue 


//  Rerun function  Start: 



int load_particle_rerun_data() {
    FILE *file = fopen("rerun_data/particle_rerun_data.txt", "r");
    if (file == NULL) {
        printf("Rerun data file not found. Starting from initial state.\n");
        return 0;  // failed to load
    }

    int count = fscanf(file,
        "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
        &particle_Vx[0], &particle_Vy[0], &particle_Vz[0],
        &particle_Vxm1[0], &particle_Vym1[0], &particle_Vzm1[0],
        &particle_Wx[0], &particle_Wy[0], &particle_Wz[0],
        &particle_Wxm1[0], &particle_Wym1[0], &particle_Wzm1[0],
        &particle_Rx[0], &particle_Ry[0], &particle_Rz[0],
        &particle_Fx[0], &particle_Fy[0], &particle_Fz[0],
        &particle_Tx[0], &particle_Ty[0], &particle_Tz[0]
    );

    fclose(file);

    if (count != 21) {
        printf("Warning: Rerun data is incomplete. Got only %d values.\n", count);
        return 0;
    }

    return 1;  // successful load
}


void write_particle_rerun_data() {
    FILE *file = fopen("rerun_data/particle_rerun_data.txt", "w");  // overwrite previous state
    if (file == NULL) {
        printf("Error: Could not open particle_rerun_data.txt for writing.\n");
        return;
    }

    // Write the 21 values (same order used for loading)
    fprintf(file, 
        "%.15f\n%.15f\n%.15f\n"   // Vx, Vy, Vz
        "%.15f\n%.15f\n%.15f\n"   // Vxm1, Vym1, Vzm1
        "%.15f\n%.15f\n%.15f\n"   // Wx, Wy, Wz
        "%.15f\n%.15f\n%.15f\n"   // Wxm1, Wym1, Wzm1
        "%.15f\n%.15f\n%.15f\n"   // Rx, Ry, Rz - particle 
        "%.15f\n%.15f\n%.15f\n"   // Fx, Fy, Fz - particle 
        "%.15f\n%.15f\n%.15f\n",  // Tx, Ty, Tz - particle 
        *particle_Vx, *particle_Vy, *particle_Vz,
        *particle_Vxm1, *particle_Vym1, *particle_Vzm1,
        *particle_Wx, *particle_Wy, *particle_Wz,
        *particle_Wxm1, *particle_Wym1, *particle_Wzm1,
        *particle_Rx, *particle_Ry, *particle_Rz, 
        *particle_Fx, *particle_Fy, *particle_Fz,
        *particle_Tx, *particle_Ty, *particle_Tz
    );

    fclose(file);   
}



void write_node_data_for_rerun() {
    	write_variable_to_file(node_Vx, "rerun_data/rerun_node_Vx.txt");
    	write_variable_to_file(node_Vy, "rerun_data/rerun_node_Vy.txt");
    	write_variable_to_file(node_Vz, "rerun_data/rerun_node_Vz.txt");
	write_variable_to_file(node_rho, "rerun_data/rerun_node_rho.txt");
    
    
    // fprop 
    
	write_variable_to_file(fprop0, "rerun_data/rerun_data_fprop0.txt");
	write_variable_to_file(fprop1, "rerun_data/rerun_data_fprop1.txt");
	write_variable_to_file(fprop2, "rerun_data/rerun_data_fprop2.txt");
	write_variable_to_file(fprop3, "rerun_data/rerun_data_fprop3.txt");
	write_variable_to_file(fprop4, "rerun_data/rerun_data_fprop4.txt");
	write_variable_to_file(fprop5, "rerun_data/rerun_data_fprop5.txt");
	write_variable_to_file(fprop6, "rerun_data/rerun_data_fprop6.txt");
	write_variable_to_file(fprop7, "rerun_data/rerun_data_fprop7.txt");
	write_variable_to_file(fprop8, "rerun_data/rerun_data_fprop8.txt");
	write_variable_to_file(fprop9, "rerun_data/rerun_data_fprop9.txt");
	write_variable_to_file(fprop10, "rerun_data/rerun_data_fprop10.txt");
	write_variable_to_file(fprop11, "rerun_data/rerun_data_fprop11.txt");
	write_variable_to_file(fprop12, "rerun_data/rerun_data_fprop12.txt");
	write_variable_to_file(fprop13, "rerun_data/rerun_data_fprop13.txt");
	write_variable_to_file(fprop14, "rerun_data/rerun_data_fprop14.txt");
	write_variable_to_file(fprop15, "rerun_data/rerun_data_fprop15.txt");
	write_variable_to_file(fprop16, "rerun_data/rerun_data_fprop16.txt");
	write_variable_to_file(fprop17, "rerun_data/rerun_data_fprop17.txt");
	write_variable_to_file(fprop18, "rerun_data/rerun_data_fprop18.txt");

    
    

    
    
}




void load_variable_from_file(double *var, const char *filename) {
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        printf("Error: Could not open %s for reading.\n", filename);
        return;
    }
/*
    for (int i = 0; i < NDIM; ++i) {
        fscanf(file, "%lf", &var[i]);
    }
*/

for (int i = 0; i < NDIM; ++i) {
    if (fscanf(file, "%lf", &var[i]) != 1) {
        printf("Error: Failed to read value %d from %s\n", i, filename);
        break;  // or return; if you want to exit immediately
    }
}

    fclose(file);
}

void load_node_data_from_rerun() {
    	load_variable_from_file(node_Vx, "rerun_data/rerun_node_Vx.txt");
    	load_variable_from_file(node_Vy, "rerun_data/rerun_node_Vy.txt");
    	load_variable_from_file(node_Vz, "rerun_data/rerun_node_Vz.txt");
    	load_variable_from_file(node_rho, "rerun_data/rerun_node_rho.txt");
    
    // fprop 
     
	load_variable_from_file(fprop0, "rerun_data/rerun_data_fprop0.txt");
	load_variable_from_file(fprop1, "rerun_data/rerun_data_fprop1.txt");
	load_variable_from_file(fprop2, "rerun_data/rerun_data_fprop2.txt");
	load_variable_from_file(fprop3, "rerun_data/rerun_data_fprop3.txt");
	load_variable_from_file(fprop4, "rerun_data/rerun_data_fprop4.txt");
	load_variable_from_file(fprop5, "rerun_data/rerun_data_fprop5.txt");
	load_variable_from_file(fprop6, "rerun_data/rerun_data_fprop6.txt");
	load_variable_from_file(fprop7, "rerun_data/rerun_data_fprop7.txt");
	load_variable_from_file(fprop8, "rerun_data/rerun_data_fprop8.txt");
	load_variable_from_file(fprop9, "rerun_data/rerun_data_fprop9.txt");
	load_variable_from_file(fprop10, "rerun_data/rerun_data_fprop10.txt");
	load_variable_from_file(fprop11, "rerun_data/rerun_data_fprop11.txt");
	load_variable_from_file(fprop12, "rerun_data/rerun_data_fprop12.txt");
	load_variable_from_file(fprop13, "rerun_data/rerun_data_fprop13.txt");
	load_variable_from_file(fprop14, "rerun_data/rerun_data_fprop14.txt");
	load_variable_from_file(fprop15, "rerun_data/rerun_data_fprop15.txt");
	load_variable_from_file(fprop16, "rerun_data/rerun_data_fprop16.txt");
	load_variable_from_file(fprop17, "rerun_data/rerun_data_fprop17.txt");
	load_variable_from_file(fprop18, "rerun_data/rerun_data_fprop18.txt");

    
    
}



// End Rerun functions : 





// Squirmer funs start: 

void calculate_squirmer_orientation()
{

calculate_squirmer_orientation_kernel<<<grid, block>>>(SQUIRMER_Ex, SQUIRMER_Ey, SQUIRMER_Ez, particle_Wx, particle_Wy, particle_Wz); 

cudaDeviceSynchronize();
}

void calculate_squirmer_surf_velocity_components()
{

		  calculate_squirmer_surf_velocity_components_kernel<<<grid, block>>>(node_phi, DX, DY, DZ, 
                                            SQUIRMER_Ex, SQUIRMER_Ey, SQUIRMER_Ez, 
                                            phi_node_squirmer_VxSURF, phi_node_squirmer_VySURF, phi_node_squirmer_VzSURF,  
                                            SQUIRMER_B1, SQUIRMER_BETA, m,  RADIUS,  NDIM) ; 
       		  cudaDeviceSynchronize(); 
}

                                             







// End Squirmer funs













void free_memory() {
    // Free memory 
    cudaFree(w);
    cudaFree(cx);
    cudaFree(cy);
    cudaFree(cz);
    
    cudaFree(node_Vx);
    cudaFree(node_Vy);
    cudaFree(node_Vz);
    cudaFree(node_rho);

    cudaFree(f0);
    cudaFree(f1);
    cudaFree(f2);
    cudaFree(f3);
    cudaFree(f4);
    cudaFree(f5);
    cudaFree(f6);
    cudaFree(f7);
    cudaFree(f8);
    cudaFree(f9);
    cudaFree(f10);
    cudaFree(f11);
    cudaFree(f12);
    cudaFree(f13);
    cudaFree(f14);
    cudaFree(f15);
    cudaFree(f16);
    cudaFree(f17);
    cudaFree(f18);

    cudaFree(feq0);
    cudaFree(feq1);
    cudaFree(feq2);
    cudaFree(feq3);
    cudaFree(feq4);
    cudaFree(feq5);
    cudaFree(feq6);
    cudaFree(feq7);
    cudaFree(feq8);
    cudaFree(feq9);
    cudaFree(feq10);
    cudaFree(feq11);
    cudaFree(feq12);
    cudaFree(feq13);
    cudaFree(feq14);
    cudaFree(feq15);
    cudaFree(feq16);
    cudaFree(feq17);
    cudaFree(feq18);

    cudaFree(fprop0);
    cudaFree(fprop1);
    cudaFree(fprop2);
    cudaFree(fprop3);
    cudaFree(fprop4);
    cudaFree(fprop5);
    cudaFree(fprop6);
    cudaFree(fprop7);
    cudaFree(fprop8);
    cudaFree(fprop9);
    cudaFree(fprop10);
    cudaFree(fprop11);
    cudaFree(fprop12);
    cudaFree(fprop13);
    cudaFree(fprop14);
    cudaFree(fprop15);
    cudaFree(fprop16);
    cudaFree(fprop17);
    cudaFree(fprop18);
}



















