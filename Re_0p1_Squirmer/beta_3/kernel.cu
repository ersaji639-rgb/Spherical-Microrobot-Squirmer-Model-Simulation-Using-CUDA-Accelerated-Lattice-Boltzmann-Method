#include "kernel.h"
//#include "parameter.h"

__global__ void initialize_node_quantites(double *node_Vx,double *node_Vy,double *node_Vz,double *node_rho, int NDIM)
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM)
    {
        node_Vx[idx] = 0.0;
        node_Vy[idx] = 0.0;
        node_Vz[idx] = 0.0;
        node_rho[idx] = 1.0;
    }
}






__global__ void initialize_f(double *f0,double *f1,double *f2,double *f3,double *f4,double *f5,double *f6,double *f7,double *f8,double *f9,double *f10,double *f11,double *f12,double *f13,double *f14,double *f15,double *f16,double *f17,double *f18, int NDIM, double *w) 
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM)
    {
        f0[idx]  = w[0]; 
        f1[idx]  = w[1];
        f2[idx]  = w[2];
        f3[idx]  = w[3];
        f4[idx]  = w[4];
        f5[idx]  = w[5];
        f6[idx]  = w[6];
        f7[idx]  = w[7];
        f8[idx]  = w[8];
        f9[idx]  = w[9];
        f10[idx] = w[10];
        f11[idx] = w[11];
        f12[idx] = w[12];
        f13[idx] = w[13];
        f14[idx] = w[14];
        f15[idx] = w[15];
        f16[idx] = w[16];
        f17[idx] = w[17];
        f18[idx] = w[18];

      
        
    }
}



__global__ void initialize_fprop(double *fprop0,double *fprop1,double *fprop2,double *fprop3,double *fprop4,double *fprop5,double *fprop6,double *fprop7,double *fprop8,double *fprop9,double *fprop10,double *fprop11,double *fprop12,double *fprop13,double *fprop14,double *fprop15,double *fprop16,double *fprop17,double *fprop18, int NDIM, double *w) 
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM)
    {
        fprop0[idx]  = w[0]; 
        fprop1[idx]  = w[1];
        fprop2[idx]  = w[2];
        fprop3[idx]  = w[3];
        fprop4[idx]  = w[4];
        fprop5[idx]  = w[5];
        fprop6[idx]  = w[6];
        fprop7[idx]  = w[7];
        fprop8[idx]  = w[8];
        fprop9[idx]  = w[9];
        fprop10[idx] = w[10];
        fprop11[idx] = w[11];
        fprop12[idx] = w[12];
        fprop13[idx] = w[13];
        fprop14[idx] = w[14];
        fprop15[idx] = w[15];
        fprop16[idx] = w[16];
        fprop17[idx] = w[17];
        fprop18[idx] = w[18];

      
        
    }
}

__global__ void initialize_feq(double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18, int NDIM, double *w) 
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM)
    {
        feq0[idx]  = w[0]; 
        feq1[idx]  = w[1];
        feq2[idx]  = w[2];
        feq3[idx]  = w[3];
        feq4[idx]  = w[4];
        feq5[idx]  = w[5];
        feq6[idx]  = w[6];
        feq7[idx]  = w[7];
        feq8[idx]  = w[8];
        feq9[idx]  = w[9];
        feq10[idx] = w[10];
        feq11[idx] = w[11];
        feq12[idx] = w[12];
        feq13[idx] = w[13];
        feq14[idx] = w[14];
        feq15[idx] = w[15];
        feq16[idx] = w[16];
        feq17[idx] = w[17];
        feq18[idx] = w[18];

      
        
    }
}





/*

                __global__ void equillibrium_distribution_kernel(double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18,double *node_Vx, double *node_Vy, double *node_Vz,double *node_rho, int NDIM,int *cx, int *cy, int *cz, double *w)
                
   {
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (ix < NDIM)
    {
    
    feq0[idx] = w[0]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[0] + node_Vy[idx]*cy[0] + node_Vz[idx]*cz[0]) + 4.5 * ((node_Vx[idx] * cx[0] + node_Vy[idx]* cy[0] + node_Vz[idx] * cz[0]) *
                                   (node_Vx[idx] * cx[0] + node_Vy[idx] * cy[0] + node_Vz[idx] * cz[0])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq1[idx] = w[1]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[1] + node_Vy[idx]*cy[1] + node_Vz[idx]*cz[1]) + 4.5 * ((node_Vx[idx] * cx[1] + node_Vy[idx]* cy[1] + node_Vz[idx] * cz[1]) *
                                   (node_Vx[idx] * cx[1] + node_Vy[idx] * cy[1] + node_Vz[idx] * cz[1])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq2[idx] = w[2]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[2] + node_Vy[idx]*cy[2] + node_Vz[idx]*cz[2]) + 4.5 * ((node_Vx[idx] * cx[2] + node_Vy[idx]* cy[2] + node_Vz[idx] * cz[2]) *
                                   (node_Vx[idx] * cx[2] + node_Vy[idx] * cy[2] + node_Vz[idx] * cz[2])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq3[idx] = w[3]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[3] + node_Vy[idx]*cy[3] + node_Vz[idx]*cz[3]) + 4.5 * ((node_Vx[idx] * cx[3] + node_Vy[idx]* cy[3] + node_Vz[idx] * cz[3]) *
                                   (node_Vx[idx] * cx[3] + node_Vy[idx] * cy[3] + node_Vz[idx] * cz[3])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                  
    feq4[idx] = w[4]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[4] + node_Vy[idx]*cy[4] + node_Vz[idx]*cz[4]) + 4.5 * ((node_Vx[idx] * cx[4] + node_Vy[idx]* cy[4] + node_Vz[idx] * cz[4]) *
                                   (node_Vx[idx] * cx[4] + node_Vy[idx] * cy[4] + node_Vz[idx] * cz[4])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq5[idx] = w[5]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[5] + node_Vy[idx]*cy[5] + node_Vz[idx]*cz[5]) + 4.5 * ((node_Vx[idx] * cx[5] + node_Vy[idx]* cy[5] + node_Vz[idx] * cz[5]) *
                                   (node_Vx[idx] * cx[5] + node_Vy[idx] * cy[5] + node_Vz[idx] * cz[5])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq6[idx] = w[6]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[6] + node_Vy[idx]*cy[6] + node_Vz[idx]*cz[6]) + 4.5 * ((node_Vx[idx] * cx[6] + node_Vy[idx]* cy[6] + node_Vz[idx] * cz[6]) *
                                   (node_Vx[idx] * cx[6] + node_Vy[idx] * cy[6] + node_Vz[idx] * cz[6])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq7[idx] = w[7]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[7] + node_Vy[idx]*cy[7] + node_Vz[idx]*cz[7]) + 4.5 * ((node_Vx[idx] * cx[7] + node_Vy[idx]* cy[7] + node_Vz[idx] * cz[7]) *
                                   (node_Vx[idx] * cx[7] + node_Vy[idx] * cy[7] + node_Vz[idx] * cz[7])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq8[idx] = w[8]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[8] + node_Vy[idx]*cy[8] + node_Vz[idx]*cz[8]) + 4.5 * ((node_Vx[idx] * cx[8] + node_Vy[idx]* cy[8] + node_Vz[idx] * cz[8]) *
                                   (node_Vx[idx] * cx[8] + node_Vy[idx] * cy[8] + node_Vz[idx] * cz[8])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq9[idx] = w[9]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[9] + node_Vy[idx]*cy[9] + node_Vz[idx]*cz[9]) + 4.5 * ((node_Vx[idx] * cx[9] + node_Vy[idx]* cy[9] + node_Vz[idx] * cz[9]) *
                                   (node_Vx[idx] * cx[9] + node_Vy[idx] * cy[9] + node_Vz[idx] * cz[9])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq10[idx] = w[10]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[10] + node_Vy[idx]*cy[10] + node_Vz[idx]*cz[10]) + 4.5 * ((node_Vx[idx] * cx[10] + node_Vy[idx]* cy[10] + node_Vz[idx] * cz[10]) *
                                   (node_Vx[idx] * cx[10] + node_Vy[idx] * cy[10] + node_Vz[idx] * cz[10])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq11[idx] = w[11]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[11] + node_Vy[idx]*cy[11] + node_Vz[idx]*cz[11]) + 4.5 * ((node_Vx[idx] * cx[11] + node_Vy[idx]* cy[11] + node_Vz[idx] * cz[11]) *
                                   (node_Vx[idx] * cx[11] + node_Vy[idx] * cy[11] + node_Vz[idx] * cz[11])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                  
    feq12[idx] = w[12]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[12] + node_Vy[idx]*cy[12] + node_Vz[idx]*cz[12]) + 4.5 * ((node_Vx[idx] * cx[12] + node_Vy[idx]* cy[12] + node_Vz[idx] * cz[12]) *
                                   (node_Vx[idx] * cx[12] + node_Vy[idx] * cy[12] + node_Vz[idx] * cz[12])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq13[idx] = w[13]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[13] + node_Vy[idx]*cy[13] + node_Vz[idx]*cz[13]) + 4.5 * ((node_Vx[idx] * cx[13] + node_Vy[idx]* cy[13] + node_Vz[idx] * cz[13]) *
                                   (node_Vx[idx] * cx[13] + node_Vy[idx] * cy[13] + node_Vz[idx] * cz[13])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq14[idx] = w[14]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[14] + node_Vy[idx]*cy[14] + node_Vz[idx]*cz[14]) + 4.5 * ((node_Vx[idx] * cx[14] + node_Vy[idx]* cy[14] + node_Vz[idx] * cz[14]) *
                                   (node_Vx[idx] * cx[14] + node_Vy[idx] * cy[14] + node_Vz[idx] * cz[14])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq15[idx] = w[15]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[15] + node_Vy[idx]*cy[15] + node_Vz[idx]*cz[15]) + 4.5 * ((node_Vx[idx] * cx[15] + node_Vy[idx]* cy[15] + node_Vz[idx] * cz[15]) *
                                   (node_Vx[idx] * cx[15] + node_Vy[idx] * cy[15] + node_Vz[idx] * cz[15])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
    
    feq16[idx] = w[16]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[16] + node_Vy[idx]*cy[16] + node_Vz[idx]*cz[16]) + 4.5 * ((node_Vx[idx] * cx[16] + node_Vy[idx]* cy[16] + node_Vz[idx] * cz[16]) *
                                   (node_Vx[idx] * cx[16] + node_Vy[idx] * cy[16] + node_Vz[idx] * cz[16])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                             
    feq17[idx] = w[17]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[17] + node_Vy[idx]*cy[17] + node_Vz[idx]*cz[17]) + 4.5 * ((node_Vx[idx] * cx[17] + node_Vy[idx]* cy[17] + node_Vz[idx] * cz[17]) *
                                   (node_Vx[idx] * cx[17] + node_Vy[idx] * cy[17] + node_Vz[idx] * cz[17])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
                                                 
    feq18[idx] = w[18]*node_rho[idx]*(1.0 + 3.0*(node_Vx[idx]*cx[18] + node_Vy[idx]*cy[18] + node_Vz[idx]*cz[18]) + 4.5 * ((node_Vx[idx] * cx[18] + node_Vy[idx]* cy[18] + node_Vz[idx] * cz[18]) *
                                   (node_Vx[idx] * cx[18] + node_Vy[idx] * cy[18] + node_Vz[idx] * cz[18])) -
                             1.5 * (node_Vx[idx] * node_Vx[idx] + node_Vy[idx] * node_Vy[idx]+ node_Vz[idx] * node_Vz[idx])); 
    
    
    
    
    }  
               
                           
    }


*/






__global__ void equilibrium_distribution_kernel(
    double *feq0, double *feq1, double *feq2, double *feq3, double *feq4, double *feq5,
    double *feq6, double *feq7, double *feq8, double *feq9, double *feq10, double *feq11,
    double *feq12, double *feq13, double *feq14, double *feq15, double *feq16, double *feq17,
    double *feq18, double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho,
    int NDIM, int *cx, int *cy, int *cz, double *w) 
{
    unsigned int idx = threadIdx.x + blockIdx.x * blockDim.x;

    if (idx < NDIM) {
        double rho = node_rho[idx];
        double Vx = node_Vx[idx];
        double Vy = node_Vy[idx];
        double Vz = node_Vz[idx];

        for (int l = 0; l < 19; l++) {
            double dot_product = Vx * cx[l] + Vy * cy[l] + Vz * cz[l];
            double feq_value = w[l] * rho * (1.0 + 3.0 * dot_product + 4.5 * dot_product * dot_product - 1.5 * (Vx * Vx + Vy * Vy + Vz * Vz));
                                               
                                               
            switch (l) {
                case 0: feq0[idx] = feq_value; break;
                case 1: feq1[idx] = feq_value; break;
                case 2: feq2[idx] = feq_value; break;
                case 3: feq3[idx] = feq_value; break;
                case 4: feq4[idx] = feq_value; break;
                case 5: feq5[idx] = feq_value; break;
                case 6: feq6[idx] = feq_value; break;
                case 7: feq7[idx] = feq_value; break;
                case 8: feq8[idx] = feq_value; break;
                case 9: feq9[idx] = feq_value; break;
                case 10: feq10[idx] = feq_value; break;
                case 11: feq11[idx] = feq_value; break;
                case 12: feq12[idx] = feq_value; break;
                case 13: feq13[idx] = feq_value; break;
                case 14: feq14[idx] = feq_value; break;
                case 15: feq15[idx] = feq_value; break;
                case 16: feq16[idx] = feq_value; break;
                case 17: feq17[idx] = feq_value; break;
                case 18: feq18[idx] = feq_value; break;
            }
        }
    }
}




/*


              __global__ void FGuo_kernel(   double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
    double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
    double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16, double *FGuo17,
    double *FGuo18,
    
    double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho,
    int *cx, int *cy, int *cz, double *w, double POISEUILLE_FORCE_X,int NDIM,double OMEGA)
    
 {
 
     unsigned int idx = threadIdx.x + blockIdx.x * blockDim.x;

    if (idx < NDIM) {
 
  
        double Vx = node_Vx[idx];
        double Vy = node_Vy[idx];
        double Vz = node_Vz[idx];
       
 
  for (int l = 0; l < 19; l++) {
  
            double dot_product = Vx * cx[l] + Vy * cy[l] + Vz * cz[l];
            double FGuo_value =  (1.0 - OMEGA / 2.0) * w[l] * ((3.0 * (cx[l] - Vx) + 9.0* (dot_product) * cx[l]) * (POISEUILLE_FORCE_X));  
                                                
                                               
                                               
            switch (l) {
                case 0: FGuo0[idx] = FGuo_value; break;
                case 1: FGuo1[idx] = FGuo_value; break;
                case 2: FGuo2[idx] = FGuo_value; break;
                case 3: FGuo3[idx] = FGuo_value; break;
                case 4: FGuo4[idx] = FGuo_value; break;
                case 5: FGuo5[idx] = FGuo_value; break;
                case 6: FGuo6[idx] = FGuo_value; break;
                case 7: FGuo7[idx] = FGuo_value; break;
                case 8: FGuo8[idx] = FGuo_value; break;
                case 9: FGuo9[idx] = FGuo_value; break;
                case 10: FGuo10[idx] = FGuo_value; break;
                case 11: FGuo11[idx] = FGuo_value; break;
                case 12: FGuo12[idx] = FGuo_value; break;
                case 13: FGuo13[idx] = FGuo_value; break;
                case 14: FGuo14[idx] = FGuo_value; break;
                case 15: FGuo15[idx] = FGuo_value; break;
                case 16: FGuo16[idx] = FGuo_value; break;
                case 17: FGuo17[idx] = FGuo_value; break;
                case 18: FGuo18[idx] = FGuo_value; break;
            }
        }
 
 
 
 }
 
 }   
    
  
  */
  
  __global__ void FGuo_kernel(double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
                             double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
                             double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16,
                             double *FGuo17, double *FGuo18,
                             double *node_Vx, double *node_Vy, double *node_Vz,
                             double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz,
                             int *cx, int *cy, int *cz, double *w,
                             double POISEUILLE_FORCE_X, int NDIM, double *node_OMEGA, int PARTICLE,  double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF)
{
    unsigned int idx = threadIdx.x + blockIdx.x * blockDim.x;

    if (idx < NDIM) {
        double Vx = node_Vx[idx];
        double Vy = node_Vy[idx];
        double Vz = node_Vz[idx];

        for (int l = 0; l < 19; l++) {
            double FGuo_value;

            #if PARTICLE 
                // Code for the PARTICLE case
                double dot_product = Vx * cx[l] + Vy * cy[l] + Vz * cz[l];
                FGuo_value = (1.0 - node_OMEGA[idx] / 2.0) * w[l] *
                              ((3.0 * (cx[l] - Vx) + 9.0 * (dot_product) * cx[l]) * (POISEUILLE_FORCE_X + phi_node_Fx[idx] +  phi_node_squirmer_VxSURF[idx]) + 
                               (3.0 * (cy[l] - Vy) + 9.0 * (dot_product) * cy[l]) * (phi_node_Fy[idx] +  phi_node_squirmer_VySURF[idx]) +
                               (3.0 * (cz[l] - Vz) + 9.0 * (dot_product) * cz[l]) * (phi_node_Fz[idx] +  phi_node_squirmer_VzSURF[idx] ));
             #else 
                // Code for the else case
                FGuo_value = (1.0 - node_OMEGA[idx]  / 2.0) * w[l] *
                              ((3.0 * (cx[l] - Vx) + 9.0 * (cx[l] * Vx + cy[l] * Vy + cz[l] * Vz) * cx[l]) * (POISEUILLE_FORCE_X));
            #endif

            // Assign the computed value to the appropriate FGuo array
            switch (l) {
                case 0: FGuo0[idx] = FGuo_value; break;
                case 1: FGuo1[idx] = FGuo_value; break;
                case 2: FGuo2[idx] = FGuo_value; break;
                case 3: FGuo3[idx] = FGuo_value; break;
                case 4: FGuo4[idx] = FGuo_value; break;
                case 5: FGuo5[idx] = FGuo_value; break;
                case 6: FGuo6[idx] = FGuo_value; break;
                case 7: FGuo7[idx] = FGuo_value; break;
                case 8: FGuo8[idx] = FGuo_value; break;
                case 9: FGuo9[idx] = FGuo_value; break;
                case 10: FGuo10[idx] = FGuo_value; break;
                case 11: FGuo11[idx] = FGuo_value; break;
                case 12: FGuo12[idx] = FGuo_value; break;
                case 13: FGuo13[idx] = FGuo_value; break;
                case 14: FGuo14[idx] = FGuo_value; break;
                case 15: FGuo15[idx] = FGuo_value; break;
                case 16: FGuo16[idx] = FGuo_value; break;
                case 17: FGuo17[idx] = FGuo_value; break;
                case 18: FGuo18[idx] = FGuo_value; break;
            }
        }
    }
}
     

























          __global__ void collision_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, double *feq0,double *feq1,double *feq2,double *feq3,double *feq4,double *feq5,double *feq6,double *feq7,double *feq8,double *feq9,double *feq10,double *feq11,double *feq12,double *feq13,double *feq14,double *feq15,double *feq16,double *feq17,double *feq18, double *FGuo0, double *FGuo1, double *FGuo2, double *FGuo3, double *FGuo4, double *FGuo5,
    double *FGuo6, double *FGuo7, double *FGuo8, double *FGuo9, double *FGuo10, double *FGuo11,
    double *FGuo12, double *FGuo13, double *FGuo14, double *FGuo15, double *FGuo16, double *FGuo17,
    double *FGuo18, int NDIM, double *node_OMEGA)
      {
      
      
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    	if (idx < NDIM)
    	{
    
  		 f0[idx]  = (1.0 - node_OMEGA[idx]) * fprop0[idx]  + node_OMEGA[idx] * feq0[idx] + FGuo0[idx];
  		 f1[idx]  = (1.0 - node_OMEGA[idx]) * fprop1[idx]  + node_OMEGA[idx] * feq1[idx] + FGuo1[idx];
  		 f2[idx]  = (1.0 - node_OMEGA[idx]) * fprop2[idx]  + node_OMEGA[idx] * feq2[idx] + FGuo2[idx];
  		 f3[idx]  = (1.0 - node_OMEGA[idx]) * fprop3[idx]  + node_OMEGA[idx] * feq3[idx] + FGuo3[idx];
  		 f4[idx]  = (1.0 - node_OMEGA[idx]) * fprop4[idx]  + node_OMEGA[idx] * feq4[idx] + FGuo4[idx];
  		 f5[idx]  = (1.0 - node_OMEGA[idx]) * fprop5[idx]  + node_OMEGA[idx] * feq5[idx] + FGuo5[idx];
  		 f6[idx]  = (1.0 - node_OMEGA[idx]) * fprop6[idx]  + node_OMEGA[idx] * feq6[idx] + FGuo6[idx];
  		 f7[idx]  = (1.0 - node_OMEGA[idx]) * fprop7[idx]  + node_OMEGA[idx] * feq7[idx] + FGuo7[idx];
  		 f8[idx]  = (1.0 - node_OMEGA[idx]) * fprop8[idx]  + node_OMEGA[idx] * feq8[idx] + FGuo8[idx];
  		 f9[idx]  = (1.0 - node_OMEGA[idx]) * fprop9[idx]  + node_OMEGA[idx] * feq9[idx] + FGuo9[idx];
  		 f10[idx] = (1.0 - node_OMEGA[idx]) * fprop10[idx] + node_OMEGA[idx] * feq10[idx] + FGuo10[idx];
  		 f11[idx] = (1.0 - node_OMEGA[idx]) * fprop11[idx] + node_OMEGA[idx] * feq11[idx] + FGuo11[idx];
  		 f12[idx] = (1.0 - node_OMEGA[idx]) * fprop12[idx] + node_OMEGA[idx] * feq12[idx] + FGuo12[idx];
  		 f13[idx] = (1.0 - node_OMEGA[idx]) * fprop13[idx] + node_OMEGA[idx] * feq13[idx] + FGuo13[idx];
  		 f14[idx] = (1.0 - node_OMEGA[idx]) * fprop14[idx] + node_OMEGA[idx] * feq14[idx] + FGuo14[idx];
  		 f15[idx] = (1.0 - node_OMEGA[idx]) * fprop15[idx] + node_OMEGA[idx] * feq15[idx] + FGuo15[idx];
  		 f16[idx] = (1.0 - node_OMEGA[idx]) * fprop16[idx] + node_OMEGA[idx] * feq16[idx] + FGuo16[idx];
  		 f17[idx] = (1.0 - node_OMEGA[idx]) * fprop17[idx] + node_OMEGA[idx] * feq17[idx] + FGuo17[idx];
  		 f18[idx] = (1.0 - node_OMEGA[idx]) * fprop18[idx] + node_OMEGA[idx] * feq18[idx] + FGuo18[idx];

    
    
    
    
    	}  
           
      }   
       






                 __global__ void streaming_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, int NDIM, int *cx, int *cy, int *cz, int NX, int NY, int NZ, int NPOP)
 {
       
      unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
      unsigned int idx = ix;

    	if (idx < NDIM)
    	{
    
        int k = (idx / (NX * NY));
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;
        


        for (int l = 0; l < NPOP; l++) {
         
            int newx = (i + cx[l] + NX) % NX;
            int newy = (j + cy[l] + NY) % NY;
            int newz = (k + cz[l] + NZ) % NZ;

            // Compute the linear index 
            int linear_index = newx + NX * newy + NY * NX * newz; 
  

            switch (l) {
                case 0: fprop0[linear_index] = f0[idx]; break;
                case 1: fprop1[linear_index] = f1[idx]; break;
                case 2: fprop2[linear_index] = f2[idx]; break;
                case 3: fprop3[linear_index] = f3[idx]; break;
                case 4: fprop4[linear_index] = f4[idx]; break;
                case 5: fprop5[linear_index] = f5[idx]; break;
                case 6: fprop6[linear_index] = f6[idx]; break;
                case 7: fprop7[linear_index] = f7[idx]; break;
                case 8: fprop8[linear_index] = f8[idx]; break;
                case 9: fprop9[linear_index] = f9[idx]; break;
                case 10: fprop10[linear_index] = f10[idx]; break;
                case 11: fprop11[linear_index] = f11[idx]; break;
                case 12: fprop12[linear_index] = f12[idx]; break;
                case 13: fprop13[linear_index] = f13[idx]; break;
                case 14: fprop14[linear_index] = f14[idx]; break;
                case 15: fprop15[linear_index] = f15[idx]; break;
                case 16: fprop16[linear_index] = f16[idx]; break;
                case 17: fprop17[linear_index] = f17[idx]; break;
                case 18: fprop18[linear_index] = f18[idx]; break;
            }
        }
 
     }     
         
       
} 





/*


                        __global__ void boundary_condition_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double UTOP, double UBOT, int NDIM, int NX, int NY, int NZ)
    {
    
        int idx = threadIdx.x + blockIdx.x * blockDim.x;
        int totalElements = NX * NY; // total elements in top and bottom wall plane 
    
    
    // Bottom wall 
    
        if (idx < totalElements) {
        int k = 0; 
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;
      
      
        int linear_index = i + NX * j + NY * NX * k; 
      
      node_rho[linear_index] = f0[linear_index] +  f1[linear_index] + f2[linear_index] +  f3[linear_index] + f4[linear_index] +  f7[linear_index] + f12[linear_index] +  f8[linear_index] +  f11[linear_index] + 2.0*( f13[linear_index] + f15[linear_index] + f9[linear_index] + f17[linear_index]  +  f5[linear_index] ); 
      
      fprop18[linear_index]  =  f15[linear_index]; 
      fprop16[linear_index]  =  f17[linear_index]; 
      fprop6[linear_index]   =  f5[linear_index]; 
      
      fprop10[linear_index]  =  f13[linear_index]   + (1.0/6.0)*node_rho[linear_index]*UTOP;
      fprop14[linear_index]  =  f9[linear_index]    - (1.0/6.0)*node_rho[linear_index]*UTOP;
      
      
      // TOP 
      
 
                               }
    
         if (idx < totalElements) {
        int k = NZ-1; 
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;
      
      
        int linear_index = i + NX * j + NY * NX * k; 
      
      node_rho[linear_index] = f0[linear_index] +  f1[linear_index] + f2[linear_index] +  f3[linear_index] + f4[linear_index] +  f7[linear_index] + f12[linear_index] +  f8[linear_index] +  f11[linear_index] + 2.0*( f18[linear_index] + f10[linear_index] + f16[linear_index] + f14[linear_index]  +  f6[linear_index] ); 
      
      fprop15[linear_index]  =  f18[linear_index]; 
      fprop17[linear_index]  =  f16[linear_index]; 
      fprop5[linear_index]   =  f6[linear_index]; 
      
      fprop13[linear_index]  =  f10[linear_index]   - (1.0/6.0)*node_rho[linear_index]*UBOT;
      fprop9[linear_index]   =  f14[linear_index]   + (1.0/6.0)*node_rho[linear_index]*UBOT;
      
      
     
    
    }
    
    
    
    }  

*/


/*



__global__ void boundary_condition_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, double *node_rho, double UTOP, double UBOT, int NDIM, int NX, int NY, int NZ)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;
    int totalElements = NX * NY; // Total elements in the top and bottom wall plane

    if (idx < totalElements) {
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;

        // Bottom wall (k = 0)
        int k = 0; // First use
        int linear_index = i + NX * j + NY * NX * k; // First use

        node_rho[linear_index] = f0[linear_index] + f1[linear_index] + f2[linear_index] + f3[linear_index] + f4[linear_index] +
                                 f7[linear_index] + f12[linear_index] + f8[linear_index] + f11[linear_index] +
                                 2.0 * (f13[linear_index] + f15[linear_index] + f9[linear_index] + f17[linear_index] + f5[linear_index]);

        fprop18[linear_index] = f15[linear_index];
        fprop16[linear_index] = f17[linear_index];
        fprop6[linear_index] = f5[linear_index];

        fprop10[linear_index] = f13[linear_index] + (1.0 / 6.0) * node_rho[linear_index] * UTOP;
        fprop14[linear_index] = f9[linear_index] - (1.0 / 6.0) * node_rho[linear_index] * UTOP;

        // Top wall (k = NZ-1)
        k = NZ - 1; 
        linear_index = i + NX * j + NY * NX * k; 

        node_rho[linear_index] = f0[linear_index] + f1[linear_index] + f2[linear_index] + f3[linear_index] + f4[linear_index] +
                                 f7[linear_index] + f12[linear_index] + f8[linear_index] + f11[linear_index] +
                                 2.0 * (f18[linear_index] + f10[linear_index] + f16[linear_index] + f14[linear_index] + f6[linear_index]);

        fprop15[linear_index] = f18[linear_index];
        fprop17[linear_index] = f16[linear_index];
        fprop5[linear_index] = f6[linear_index];

        fprop13[linear_index] = f10[linear_index] - (1.0 / 6.0) * node_rho[linear_index] * UBOT;
        fprop9[linear_index] = f14[linear_index] + (1.0 / 6.0) * node_rho[linear_index] * UBOT;
    }
}



*/

__global__ void boundary_condition_kernel(double *f0, double *f1, double *f2, double *f3, double *f4, double *f5, double *f6, double *f7, double *f8, double *f9, double *f10, double *f11, double *f12, double *f13, double *f14, double *f15, double *f16, double *f17, double *f18, double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18, double *node_rho, double UTOP, double UBOT, int NDIM, int NX, int NY, int NZ)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;
  //  int totalElements = NX * NY; // Total elements in the top and bottom wall plane

    // Bottom wall 
    if (idx >= 0 && idx < NX*NY) {
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;
        int k = 0;  // Bottom wall at k = 0

        int linear_index = i + NX * j + NY * NX * k;

             // node_rho for the bottom wall
        node_rho[linear_index] = f0[linear_index] + f1[linear_index] + f2[linear_index] + f3[linear_index] + f4[linear_index] +
                                 f7[linear_index] + f12[linear_index] + f8[linear_index] + f11[linear_index] +
                                 2.0 * (f18[linear_index] + f10[linear_index] + f16[linear_index] + f14[linear_index] + f6[linear_index]);

       
        fprop15[linear_index] = f18[linear_index];
        fprop17[linear_index] = f16[linear_index];
        fprop5[linear_index] = f6[linear_index];

        fprop13[linear_index] = f10[linear_index] - (1.0 / 6.0) * node_rho[linear_index] * UBOT;
        fprop9[linear_index] = f14[linear_index] + (1.0 / 6.0) * node_rho[linear_index] * UBOT;
    
    
    }

    // Top wall 
    else if (idx >= (NDIM - NX*NY) && idx < NDIM) {
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;
        int k = NZ - 1; // Top wall at k = NZ - 1

        int linear_index = i + NX * j + NY * NX * k;

  
    
    
    
     // node_rho for the top wall
        node_rho[linear_index] = f0[linear_index] + f1[linear_index] + f2[linear_index] + f3[linear_index] + f4[linear_index] +
                                 f7[linear_index] + f12[linear_index] + f8[linear_index] + f11[linear_index] +
                                 2.0 * (f13[linear_index] + f15[linear_index] + f9[linear_index] + f17[linear_index] + f5[linear_index]);

      
        fprop18[linear_index] = f15[linear_index];
        fprop16[linear_index] = f17[linear_index];
        fprop6[linear_index] = f5[linear_index];

        fprop10[linear_index] = f13[linear_index] + (1.0 / 6.0) * node_rho[linear_index] * UTOP;
        fprop14[linear_index] = f9[linear_index] - (1.0 / 6.0) * node_rho[linear_index] * UTOP;
    
    }

    
 
}



















                        __global__ void Calculate_macroscopic_kernel(double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double *node_Vx, double *node_Vy, double *node_Vz, int *cx, int *cy, int *cz,int NDIM, double POISEUILLE_FORCE_X){
                        
                        
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    	if (idx < NDIM)
    	{
    
    
    
  	 node_rho[idx] =  fprop0[idx] + fprop1[idx] +  fprop2[idx] + fprop3[idx] +  fprop4[idx] + fprop5[idx] +  fprop6[idx] + fprop7[idx] +  fprop8[idx] + fprop9[idx] +  fprop10[idx] + fprop11[idx] +  fprop12[idx] + fprop13[idx] +  fprop14[idx] + fprop15[idx] + fprop16[idx] +  fprop17[idx] +fprop18[idx]; 
    

    
        node_Vx[idx] =  (fprop0[idx]*cx[0] + fprop1[idx]*cx[1] +  fprop2[idx]*cx[2] + fprop3[idx]*cx[3] +  fprop4[idx]*cx[4] + fprop5[idx]*cx[5] +  fprop6[idx]*cx[6] + fprop7[idx]*cx[7] +  fprop8[idx]*cx[8] + fprop9[idx]*cx[9] +  fprop10[idx]*cx[10] + fprop11[idx]*cx[11] +  fprop12[idx]*cx[12] + fprop13[idx]*cx[13] +  fprop14[idx]*cx[14] + fprop15[idx]*cx[15] + fprop16[idx]*cx[16] +  fprop17[idx]*cx[17] +fprop18[idx]*cx[18])/node_rho[idx]  +  POISEUILLE_FORCE_X/(2.0*node_rho[idx]); ; 
    
        node_Vy[idx] =  (fprop0[idx]*cy[0] + fprop1[idx]*cy[1] +  fprop2[idx]*cy[2] + fprop3[idx]*cy[3] +  fprop4[idx]*cy[4] + fprop5[idx]*cy[5] +  fprop6[idx]*cy[6] + fprop7[idx]*cy[7] +  fprop8[idx]*cy[8] + fprop9[idx]*cy[9] +  fprop10[idx]*cy[10] + fprop11[idx]*cy[11] +  fprop12[idx]*cy[12] + fprop13[idx]*cy[13] +  fprop14[idx]*cy[14] + fprop15[idx]*cy[15] + fprop16[idx]*cy[16] +  fprop17[idx]*cy[17] +fprop18[idx]*cy[18])/node_rho[idx]; 
    
        node_Vz[idx] =  (fprop0[idx]*cz[0] + fprop1[idx]*cz[1] +  fprop2[idx]*cz[2] + fprop3[idx]*cz[3] +  fprop4[idx]*cz[4] + fprop5[idx]*cz[5] +  fprop6[idx]*cz[6] + fprop7[idx]*cz[7] +  fprop8[idx]*cz[8] + fprop9[idx]*cz[9] +  fprop10[idx]*cz[10] + fprop11[idx]*cz[11] +  fprop12[idx]*cz[12] + fprop13[idx]*cz[13] +  fprop14[idx]*cz[14] + fprop15[idx]*cz[15] + fprop16[idx]*cz[16] +  fprop17[idx]*cz[17] +fprop18[idx]*cz[18])/node_rho[idx]; 
                     
                        
       }                    
                        
                        
}  





// Particle Kernel def 
         __global__ void particle_PVFT_initialization_kernel( 
         double *particle_Rx, double *particle_Ry, double *particle_Rz, double *particle_Wx, double *particle_Wy, double *particle_Wz, double *particle_Wxm1, double *particle_Wym1, double *particle_Wzm1,double *particle_Fx, double *particle_Fy, double *particle_Fz,double *particle_Tx, double *particle_Ty, double *particle_Tz,double *particle_Vx, double *particle_Vy, double *particle_Vz,double *particle_Vxm1, double *particle_Vym1, double *particle_Vzm1,double particle_Rx0, double particle_Ry0, double particle_Rz0,double particle_Vx0, double particle_Vy0, double particle_Vz0,double particle_Wx0, double particle_Wy0, double particle_Wz0,double particle_Fx0,double particle_Fy0, double particle_Fz0,double particle_Tx0, double particle_Ty0, double particle_Tz0, double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez,double SQUIRMER_Ex0, double SQUIRMER_Ey0, double SQUIRMER_Ez0 )
         {


    int idx = threadIdx.x + blockIdx.x * blockDim.x;

 
	if (idx < 1)
	{
       
        // PARTICLE INITIAL POSITION 
	particle_Rx[idx] = particle_Rx0; 
	particle_Ry[idx] = particle_Ry0; 
	particle_Rz[idx] = particle_Rz0; 
	// PARTICLE INITIAL TRANSLATIONAL VELOCITY 
	particle_Vx[idx] = particle_Vx0;
	particle_Vy[idx] = particle_Vy0;  
	particle_Vz[idx] = particle_Vz0; 
	// PARTICLE INITIAL TRANSLATIONAL VELOCITY USED FOR ADDED MASS
	particle_Vxm1[idx] =  0.0; 
	particle_Vym1[idx] =  0.0; 
	particle_Vzm1[idx]=  0.0; 
	// PARTICLE INITIAL ROTATIONAL VELOCITY 
	particle_Wx[idx] = particle_Wx0; 
	particle_Wy[idx] = particle_Wy0; 
	particle_Wz[idx] = particle_Wz0; 
	// PARTICLE INITIAL ROTATIONAL VELOCITY USED FOR ADDED MASS
	particle_Wxm1[idx] = 0.0;
	particle_Wym1[idx] = 0.0;
        particle_Wzm1[idx] = 0.0;
 	// PARTICLE INITIAL FORCE 
	particle_Fx[idx] = particle_Fx0; 
	particle_Fy[idx] = particle_Fy0;
	particle_Fz[idx] = particle_Fz0;
	// PARTICLE INITIAL TORQUE
	particle_Tx[idx] = particle_Tx0; 
	particle_Ty[idx] = particle_Ty0; 
	particle_Tz[idx] = particle_Tz0; 
	
	// Initialize Squirmer Orientation: 
	
	SQUIRMER_Ex[idx] = SQUIRMER_Ex0; 
	SQUIRMER_Ey[idx] = SQUIRMER_Ey0;
	SQUIRMER_Ez[idx] = SQUIRMER_Ez0;  
	
	
		
	}
 }





      __global__ void initialize_phi_node_F_kernel(double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz, int NDIM)
    {
    
        unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
        unsigned int idx = ix;

    	if (idx < NDIM)
    	{
    	phi_node_Fx[idx] = 0.0; 
    	phi_node_Fy[idx] = 0.0; 
    	phi_node_Fz[idx] = 0.0; 
    	
    	
    	}
    
    
    
    
    
    }


__global__ void update_particle_translation_velocity_kernel(
    double *particle_Fx, double *particle_Fy, double *particle_Fz,
    double *particle_Fx_addedMass, double *particle_Fy_addedMass, double *particle_Fz_addedMass,
    double particle_MASS, double *particle_Vxm1,  double *particle_Vym1,  double *particle_Vzm1,
    double *particle_Vx, double *particle_Vy, double *particle_Vz, 
    double particle_MASS_INV, int N_particles) 
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;

    
    if (idx < N_particles)
    {
        // ADDED MASS FOR FORCE IN X-DIRECTION 
        particle_Fx_addedMass[idx] = particle_MASS * (particle_Vx[idx] - particle_Vxm1[idx]); 
        particle_Vxm1[idx] = particle_Vx[idx]; 

        // Update X-direction velocity
        particle_Vx[idx] = particle_Vx[idx] + 1.0*particle_MASS_INV * (particle_Fx[idx] + 0.0*particle_Fx_addedMass[idx] );

        // ADDED MASS FOR FORCE IN Y-DIRECTION 
        particle_Fy_addedMass[idx] = particle_MASS * (particle_Vy[idx] - particle_Vym1[idx]); 
        particle_Vym1[idx] = particle_Vy[idx]; 

        // Update Y-direction velocity
        particle_Vy[idx] = particle_Vy[idx] + 1.0*particle_MASS_INV * (particle_Fy[idx] + 0.0*particle_Fy_addedMass[idx]);

       // ADDED MASS FOR FORCE IN Z-DIRECTION 
        particle_Fz_addedMass[idx] = particle_MASS * (particle_Vz[idx] - particle_Vzm1[idx]); 
        particle_Vzm1[idx] = particle_Vz[idx]; 

        // Update Z-direction velocity
        particle_Vz[idx] = particle_Vz[idx] + 1.0*particle_MASS_INV * (particle_Fz[idx] + 0.0*particle_Fz_addedMass[idx]);
    }
}



__global__ void update_particle_angular_velocity_kernel(
    double *particle_Tx, double *particle_Ty, double *particle_Tz,
    double *particle_Tx_addedMass, double *particle_Ty_addedMass, double *particle_Tz_addedMass, 
    double *particle_Wx, double *particle_Wy, double *particle_Wz, 
    double *particle_Wxm1, double *particle_Wym1, double *particle_Wzm1,  
    int N_particles, double particle_MOI, double particle_MOI_INV)  
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;  // Define idx

    
    if (idx < N_particles)
    {
        // ADDED MASS FOR TORQUE IN X-DIRECTION 
        particle_Tx_addedMass[idx] = particle_MOI * (particle_Wx[idx] - particle_Wxm1[idx]); 
        particle_Wxm1[idx] = particle_Wx[idx];

        // ADDED MASS FOR TORQUE IN Y-DIRECTION 
        particle_Ty_addedMass[idx] = particle_MOI * (particle_Wy[idx] - particle_Wym1[idx]); 
        particle_Wym1[idx] = particle_Wy[idx];

        // ADDED MASS FOR TORQUE IN Z-DIRECTION 
        particle_Tz_addedMass[idx] = particle_MOI * (particle_Wz[idx] - particle_Wzm1[idx]); 
        particle_Wzm1[idx] = particle_Wz[idx];

        // UPDATING PARTICLE ANGULAR VELOCITY            
        particle_Wx[idx] = particle_Wx[idx] + 1.0*particle_MOI_INV * (particle_Tx[idx] + 0.0*particle_Tx_addedMass[idx]); 
        particle_Wy[idx] = particle_Wy[idx] + 1.0*particle_MOI_INV * (particle_Ty[idx] + 0.0*particle_Ty_addedMass[idx] - 0.0); 
        particle_Wz[idx] = particle_Wz[idx] + 1.0*particle_MOI_INV * (particle_Tz[idx] + 0.0*particle_Tz_addedMass[idx]); 
    }
}





__global__ void update_particle_position_kernel(
    double *particle_Rx, double *particle_Ry, double *particle_Rz, 
    double *particle_Vx, double *particle_Vy, double *particle_Vz, 
    double *particle_Vxm1, double *particle_Vym1, double *particle_Vzm1, 
    double LX, double LY, int N_particles) 
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;

   
    if (idx < N_particles)
    {
        // Update particle positions using the average velocity
        particle_Rx[idx] = particle_Rx[idx] + 1.0*(particle_Vx[idx] + particle_Vxm1[idx]) / 2.0; 
        particle_Ry[idx] = particle_Ry[idx] + 1.0*(particle_Vy[idx] + particle_Vym1[idx]) / 2.0; 
        particle_Rz[idx] = particle_Rz[idx] + 1.0*(particle_Vz[idx] + particle_Vzm1[idx]) / 2.0; 

        /*
        Alternatively,  update using just the current velocity:
        particle_Rx[idx] = particle_Rx[idx] + particle_Vx[idx]; 
        particle_Ry[idx] = particle_Ry[idx] + particle_Vy[idx]; 
        particle_Rz[idx] = particle_Rz[idx] + particle_Vz[idx];
        */

        // PARTICLE PERIODICITY IN X-DIRECTION
        if (particle_Rx[idx] >= LX) 
        {
            particle_Rx[idx] = particle_Rx[idx] - LX; 
        }
        else if (particle_Rx[idx] < 0)
        {
            particle_Rx[idx] = particle_Rx[idx] + LX;
        }

        // PARTICLE PERIODICITY IN Y-DIRECTION
        if (particle_Ry[idx] >= LY) 
        {
            particle_Ry[idx] = particle_Ry[idx] - LY; 
        }
        else if (particle_Ry[idx] < 0)
        {
            particle_Ry[idx] = particle_Ry[idx] + LY; 
        }
    }
}



__global__ void particle_repulsionForce_kernel(
    double *particle_Fz_repulsion, double *particle_Rz, double *particle_Vz, 
    double particle_MASS, double particle_MASS_INV, int N_particles, 
    double RADIUS, double LZ)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;

    // Boundary check for the number of particles
    if (idx < N_particles)
    {
        // Constants for repulsion force
        double Cij = (particle_MASS * (0.0005 * 0.0005)) / RADIUS;
        double EpsW = 0.0001;
        double Ri = RADIUS;
        double Rj = 0.0; // Wall
        double Eps = 1.5; // 1.5*DY, DY-grid spacing=1.0

        // Get particle position in the z-direction
        double Xi = particle_Rz[idx];
        double Xj = 0;

        // Determine the wall position
        if (particle_Rz[idx] > LZ / 2.0)
        {
            Xj = LZ;
        }
        else if (particle_Rz[idx] < LZ / 2.0)
        {
            Xj = 0;
        }

        // Calculate the distance between the particle and the wall
        double Sij = fabs(Xi - Xj);
        double RCutoff = Ri + Rj + Eps;

        // Compute the repulsion force
        if (Sij <= RCutoff)
        {
            particle_Fz_repulsion[idx] = (Cij / EpsW) * pow(((Ri + Rj + Eps - Sij) / Eps), 2) * (Xi - Xj) / Sij;
        }
        else
        {
            particle_Fz_repulsion[idx] = 0.0;
        }

        // Update particle velocity in the z-direction
        particle_Vz[idx] = particle_Vz[idx] + particle_MASS_INV * particle_Fz_repulsion[idx];

        // Update particle position in the z-direction
        particle_Rz[idx] = particle_Rz[idx] + particle_Vz[idx];
    }
}




__global__ void calculate_DXDY_kernel(
    double *DX, double *DY, double *DZ,
    double *particle_Rx, double *particle_Ry, double *particle_Rz,
    int NX, int NY, int NZ, double LX, double LY)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x;
    int totalThreads = NX * NY * NZ;

    
    if (idx < totalThreads)
    {
       
        int k = (idx / (NX * NY));
        int j = (idx % (NX * NY)) / NX;
        int i = (idx % (NX * NY)) % NX;

        // Compute x, y, z based on i, j, k
        double x = (double)i + 0.5;
        double y = (double)j + 0.5;
        double z = (double)k + 0.5;

        // Flatten 3D index to 1D 
        int index3D = k * (NX * NY) + j * NX + i;

        // Calculate DX, DY, DZ 
        DX[index3D] = x - particle_Rx[0];
        DY[index3D] = y - particle_Ry[0];
        DZ[index3D] = z - particle_Rz[0];

        // Apply periodicity in X-direction
        if (DX[index3D] > LX / 2.0)
        {
            DX[index3D] =  DX[index3D]-LX;
        }
        else if (DX[index3D] < -LX / 2.0)
        {
            DX[index3D] =  DX[index3D]+LX;
        }

        // Apply periodicity in Y-direction
        if (DY[index3D] > LY / 2.0)
        {
            DY[index3D] =  DY[index3D]-LY;
        }
        else if (DY[index3D] < -LY / 2.0)
        {
            DY[index3D] =  DY[index3D]+LY;
        }
    }
}


__global__ void calculate_phi_kernel(
    double *DX, double *DY, double *DZ,
    double *node_phi, double RADIUS, double psi,
    int NX, int NY, int NZ, double PI)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x; 
    int totalThreads = NX * NY * NZ; // Total number of threads

    if (idx < totalThreads)
    {


        // Calculate distance d
        double d = RADIUS - sqrt(pow(DX[idx], 2.0) + pow(DY[idx], 2.0) + pow(DZ[idx], 2.0));

        // Calculate node_phi based on distance d
        if (d > psi / 2.0) {
            node_phi[idx] = 1.0;
        } else if (d < -psi / 2.0) {
            node_phi[idx] = 0.0;
        } else {
            node_phi[idx] = 0.5 * (sin(PI * d / psi) + 1.0);
        }
    }
}





__global__ void calculate_phi_Up_kernel(
    double *phi_Upx, double *phi_Upy, double *phi_Upz,
    double *node_phi, double *DX, double *DY, double *DZ,
    double *particle_Vx, double *particle_Vy, double *particle_Vz,
    double *particle_Wx, double *particle_Wy, double *particle_Wz,
    int NX, int NY, int NZ, double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x; 
    int totalThreads = NX * NY * NZ; // Total number of threads

    if (idx < totalThreads)
    {


        // Update phi_Upx, phi_Upy, phi_Upz 
        phi_Upx[idx] = node_phi[idx] * 
                        (particle_Vx[0] + particle_Wy[0] * DZ[idx] - particle_Wz[0] * DY[idx]) +  phi_node_squirmer_VxSURF[idx] ; // Rigid + Squirmer: 

        phi_Upy[idx] = node_phi[idx] * 
                        (particle_Vy[0] + particle_Wz[0]* DX[idx] - particle_Wx[0] * DZ[idx])  +  phi_node_squirmer_VySURF[idx];

        phi_Upz[idx] = node_phi[idx] * 
                        (particle_Vz[0] + particle_Wx[0] * DY[idx] - particle_Wy[0] * DX[idx]) +  phi_node_squirmer_VzSURF[idx];
    }
}



                        __global__ void calculate_rho_u_v_star_kernel(double *fprop0, double *fprop1, double *fprop2, double *fprop3, double *fprop4, double *fprop5, double *fprop6, double *fprop7, double *fprop8, double *fprop9, double *fprop10, double *fprop11, double *fprop12, double *fprop13, double *fprop14, double *fprop15, double *fprop16, double *fprop17, double *fprop18,double *node_rho, double *node_Vx_star, double *node_Vy_star, double *node_Vz_star, int *cx, int *cy, int *cz,int NDIM, double POISEUILLE_FORCE_X){
                        
                        
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    	if (idx < NDIM)
    	{
    
    
    
  	 node_rho[idx] =  fprop0[idx] + fprop1[idx] +  fprop2[idx] + fprop3[idx] +  fprop4[idx] + fprop5[idx] +  fprop6[idx] + fprop7[idx] +  fprop8[idx] + fprop9[idx] +  fprop10[idx] + fprop11[idx] +  fprop12[idx] + fprop13[idx] +  fprop14[idx] + fprop15[idx] + fprop16[idx] +  fprop17[idx] +fprop18[idx]; 
    

    
        node_Vx_star[idx] =  (fprop0[idx]*cx[0] + fprop1[idx]*cx[1] +  fprop2[idx]*cx[2] + fprop3[idx]*cx[3] +  fprop4[idx]*cx[4] + fprop5[idx]*cx[5] +  fprop6[idx]*cx[6] + fprop7[idx]*cx[7] +  fprop8[idx]*cx[8] + fprop9[idx]*cx[9] +  fprop10[idx]*cx[10] + fprop11[idx]*cx[11] +  fprop12[idx]*cx[12] + fprop13[idx]*cx[13] +  fprop14[idx]*cx[14] + fprop15[idx]*cx[15] + fprop16[idx]*cx[16] +  fprop17[idx]*cx[17] +fprop18[idx]*cx[18])/node_rho[idx]  +  POISEUILLE_FORCE_X/(2.0*node_rho[idx]); ; 
    
        node_Vy_star[idx] =  (fprop0[idx]*cy[0] + fprop1[idx]*cy[1] +  fprop2[idx]*cy[2] + fprop3[idx]*cy[3] +  fprop4[idx]*cy[4] + fprop5[idx]*cy[5] +  fprop6[idx]*cy[6] + fprop7[idx]*cy[7] +  fprop8[idx]*cy[8] + fprop9[idx]*cy[9] +  fprop10[idx]*cy[10] + fprop11[idx]*cy[11] +  fprop12[idx]*cy[12] + fprop13[idx]*cy[13] +  fprop14[idx]*cy[14] + fprop15[idx]*cy[15] + fprop16[idx]*cy[16] +  fprop17[idx]*cy[17] +fprop18[idx]*cy[18])/node_rho[idx]; 
    
        node_Vz_star[idx] =  (fprop0[idx]*cz[0] + fprop1[idx]*cz[1] +  fprop2[idx]*cz[2] + fprop3[idx]*cz[3] +  fprop4[idx]*cz[4] + fprop5[idx]*cz[5] +  fprop6[idx]*cz[6] + fprop7[idx]*cz[7] +  fprop8[idx]*cz[8] + fprop9[idx]*cz[9] +  fprop10[idx]*cz[10] + fprop11[idx]*cz[11] +  fprop12[idx]*cz[12] + fprop13[idx]*cz[13] +  fprop14[idx]*cz[14] + fprop15[idx]*cz[15] + fprop16[idx]*cz[16] +  fprop17[idx]*cz[17] +fprop18[idx]*cz[18])/node_rho[idx]; 
                     
                        
       }                    
                        
                        
}  




__global__ void  calculate_phi_node_F_kernel(double *phi_node_Fx,double *phi_node_Fy,double *phi_node_Fz, double *node_rho, double *phi_Upx, double *phi_Upy, double *phi_Upz,double *node_phi, double *node_Vx_star,double *node_Vy_star,double *node_Vz_star, int NDIM)
{

    int idx = threadIdx.x + blockIdx.x * blockDim.x; 
 

    if (idx < NDIM)
    { 
    double FACTOR = 1.0; //0.0:  if only pressure driven flow 
    
    phi_node_Fx[idx] = FACTOR*node_rho[idx]*( phi_Upx[idx] - node_phi[idx]*node_Vx_star[idx] );
    phi_node_Fy[idx] = FACTOR*node_rho[idx]*( phi_Upy[idx] - node_phi[idx]*node_Vy_star[idx] );
    phi_node_Fz[idx] = FACTOR*node_rho[idx]*( phi_Upz[idx] - node_phi[idx]*node_Vz_star[idx] );

    }




}



__global__ void update_node_V_kernel(double *node_Vx, double *node_Vy, double *node_Vz, double *node_rho, double *node_Vx_star, double *node_Vy_star, double *node_Vz_star,double *phi_node_Fx,double *phi_node_Fy, double *phi_node_Fz,  int NDIM)
{
    int idx = threadIdx.x + blockIdx.x * blockDim.x; 
 

    if (idx < NDIM)
    { 
    		node_Vx[idx] = node_Vx_star[idx] + phi_node_Fx[idx]/(2.0*node_rho[idx]); 
    		node_Vy[idx] = node_Vy_star[idx] + phi_node_Fy[idx]/(2.0*node_rho[idx]); 
    		node_Vz[idx] = node_Vz_star[idx] + phi_node_Fz[idx]/(2.0*node_rho[idx]); 
 
    }

}






__global__ void calculate_hydrodynamic_quantites_kernel(double *particle_Fx, double *particle_Fy, double *particle_Fz,
                                                         double *particle_Tx, double *particle_Ty, double *particle_Tz,
                                                         double *phi_node_Fx, double *phi_node_Fy, double *phi_node_Fz,
                                                         double *DX, double *DY, double *DZ, double RADIUS, double psi, 
                                                         int NX, int NY, int NZ) 
{
    // Initialize particle forces and torques inside the kernel
    if (threadIdx.x == 0 && blockIdx.x == 0) {
        particle_Fx[0] = 0.0;
        particle_Fy[0] = 0.0;
        particle_Fz[0] = 0.0;
        particle_Tx[0] = 0.0;
        particle_Ty[0] = 0.0;
        particle_Tz[0] = 0.0;
    }

    __syncthreads(); // Synchronize threads to ensure initialization is completed

    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int total_elements = NX * NY * NZ;

    if (idx < total_elements) 
    {
        atomicAdd(&particle_Fx[0], -phi_node_Fx[idx]);  
        atomicAdd(&particle_Fy[0], -phi_node_Fy[idx]);
        atomicAdd(&particle_Fz[0], -phi_node_Fz[idx]);

        atomicAdd(&particle_Tx[0], -(DY[idx] * phi_node_Fz[idx] - DZ[idx] * phi_node_Fy[idx]));
        atomicAdd(&particle_Ty[0], -(-DX[idx] * phi_node_Fz[idx] + DZ[idx] * phi_node_Fx[idx]));
        atomicAdd(&particle_Tz[0], -(DX[idx] * phi_node_Fy[idx] - DY[idx] * phi_node_Fx[idx]));
    }
}





// Start carreaue 

__global__ void initialize_node_VISCOSITY(double *node_OMEGA, double *node_TAU, double *node_NU, double TAU, double OMEGA, double NU,  int NDIM)
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM)
    {
        node_NU[idx] = NU;
        node_OMEGA[idx] = OMEGA;
        node_TAU[idx] = TAU;

    }
}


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
)
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM) {
    
    
    double factor = -3.0/(2.0*(node_TAU[idx]));  
    
        // Calculate the stress tensor components using fprop and feq for each direction
        node_Sxx[idx] =  factor * (cx[0] * cx[0] * (fprop0[idx] - feq0[idx]) + cx[1] * cx[1] * (fprop1[idx] - feq1[idx]) +
                        cx[2] * cx[2] * (fprop2[idx] - feq2[idx]) + cx[3] * cx[3] * (fprop3[idx] - feq3[idx]) +
                        cx[4] * cx[4] * (fprop4[idx] - feq4[idx]) + cx[5] * cx[5] * (fprop5[idx] - feq5[idx]) +
                        cx[6] * cx[6] * (fprop6[idx] - feq6[idx]) + cx[7] * cx[7] * (fprop7[idx] - feq7[idx]) +
                        cx[8] * cx[8] * (fprop8[idx] - feq8[idx]) + cx[9] * cx[9] * (fprop9[idx] - feq9[idx]) +
                        cx[10] * cx[10] * (fprop10[idx] - feq10[idx]) + cx[11] * cx[11] * (fprop11[idx] - feq11[idx]) +
                        cx[12] * cx[12] * (fprop12[idx] - feq12[idx]) + cx[13] * cx[13] * (fprop13[idx] - feq13[idx]) +
                        cx[14] * cx[14] * (fprop14[idx] - feq14[idx]) + cx[15] * cx[15] * (fprop15[idx] - feq15[idx]) +
                        cx[16] * cx[16] * (fprop16[idx] - feq16[idx]) + cx[17] * cx[17] * (fprop17[idx] - feq17[idx]) +
                        cx[18] * cx[18] * (fprop18[idx] - feq18[idx]));

        node_Sxy[idx] = factor * (cx[0] * cy[0] * (fprop0[idx] - feq0[idx]) + cx[1] * cy[1] * (fprop1[idx] - feq1[idx]) +
                        cx[2] * cy[2] * (fprop2[idx] - feq2[idx]) + cx[3] * cy[3] * (fprop3[idx] - feq3[idx]) +
                        cx[4] * cy[4] * (fprop4[idx] - feq4[idx]) + cx[5] * cy[5] * (fprop5[idx] - feq5[idx]) +
                        cx[6] * cy[6] * (fprop6[idx] - feq6[idx]) + cx[7] * cy[7] * (fprop7[idx] - feq7[idx]) +
                        cx[8] * cy[8] * (fprop8[idx] - feq8[idx]) + cx[9] * cy[9] * (fprop9[idx] - feq9[idx]) +
                        cx[10] * cy[10] * (fprop10[idx] - feq10[idx]) + cx[11] * cy[11] * (fprop11[idx] - feq11[idx]) +
                        cx[12] * cy[12] * (fprop12[idx] - feq12[idx]) + cx[13] * cy[13] * (fprop13[idx] - feq13[idx]) +
                        cx[14] * cy[14] * (fprop14[idx] - feq14[idx]) + cx[15] * cy[15] * (fprop15[idx] - feq15[idx]) +
                        cx[16] * cy[16] * (fprop16[idx] - feq16[idx]) + cx[17] * cy[17] * (fprop17[idx] - feq17[idx]) +
                        cx[18] * cy[18] * (fprop18[idx] - feq18[idx]));

        node_Sxz[idx] = factor * (cx[0] * cz[0] * (fprop0[idx] - feq0[idx]) + cx[1] * cz[1] * (fprop1[idx] - feq1[idx]) +
                        cx[2] * cz[2] * (fprop2[idx] - feq2[idx]) + cx[3] * cz[3] * (fprop3[idx] - feq3[idx]) +
                        cx[4] * cz[4] * (fprop4[idx] - feq4[idx]) + cx[5] * cz[5] * (fprop5[idx] - feq5[idx]) +
                        cx[6] * cz[6] * (fprop6[idx] - feq6[idx]) + cx[7] * cz[7] * (fprop7[idx] - feq7[idx]) +
                        cx[8] * cz[8] * (fprop8[idx] - feq8[idx]) + cx[9] * cz[9] * (fprop9[idx] - feq9[idx]) +
                        cx[10] * cz[10] * (fprop10[idx] - feq10[idx]) + cx[11] * cz[11] * (fprop11[idx] - feq11[idx]) +
                        cx[12] * cz[12] * (fprop12[idx] - feq12[idx]) + cx[13] * cz[13] * (fprop13[idx] - feq13[idx]) +
                        cx[14] * cz[14] * (fprop14[idx] - feq14[idx]) + cx[15] * cz[15] * (fprop15[idx] - feq15[idx]) +
                        cx[16] * cz[16] * (fprop16[idx] - feq16[idx]) + cx[17] * cz[17] * (fprop17[idx] - feq17[idx]) +
                        cx[18] * cz[18] * (fprop18[idx] - feq18[idx])); 
                        
       node_Syx[idx] = factor * (cy[0] * cx[0] * (fprop0[idx] - feq0[idx]) + cy[1] * cx[1] * (fprop1[idx] - feq1[idx]) +
                        cy[2] * cx[2] * (fprop2[idx] - feq2[idx]) + cy[3] * cx[3] * (fprop3[idx] - feq3[idx]) +
                        cy[4] * cx[4] * (fprop4[idx] - feq4[idx]) + cy[5] * cx[5] * (fprop5[idx] - feq5[idx]) +
                        cy[6] * cx[6] * (fprop6[idx] - feq6[idx]) + cy[7] * cx[7] * (fprop7[idx] - feq7[idx]) +
                        cy[8] * cx[8] * (fprop8[idx] - feq8[idx]) + cy[9] * cx[9] * (fprop9[idx] - feq9[idx]) +
                        cy[10] * cx[10] * (fprop10[idx] - feq10[idx]) + cy[11] * cx[11] * (fprop11[idx] - feq11[idx]) +
                        cy[12] * cx[12] * (fprop12[idx] - feq12[idx]) + cy[13] * cx[13] * (fprop13[idx] - feq13[idx]) +
                        cy[14] * cx[14] * (fprop14[idx] - feq14[idx]) + cy[15] * cx[15] * (fprop15[idx] - feq15[idx]) +
                        cy[16] * cx[16] * (fprop16[idx] - feq16[idx]) + cy[17] * cx[17] * (fprop17[idx] - feq17[idx]) +
                        cy[18] * cx[18] * (fprop18[idx] - feq18[idx]));

        node_Syz[idx] = factor * (cy[0] * cz[0] * (fprop0[idx] - feq0[idx]) + cy[1] * cz[1] * (fprop1[idx] - feq1[idx]) +
                        cy[2] * cz[2] * (fprop2[idx] - feq2[idx]) + cy[3] * cz[3] * (fprop3[idx] - feq3[idx]) +
                        cy[4] * cz[4] * (fprop4[idx] - feq4[idx]) + cy[5] * cz[5] * (fprop5[idx] - feq5[idx]) +
                        cy[6] * cz[6] * (fprop6[idx] - feq6[idx]) + cy[7] * cz[7] * (fprop7[idx] - feq7[idx]) +
                        cy[8] * cz[8] * (fprop8[idx] - feq8[idx]) + cy[9] * cz[9] * (fprop9[idx] - feq9[idx]) +
                        cy[10] * cz[10] * (fprop10[idx] - feq10[idx]) + cy[11] * cz[11] * (fprop11[idx] - feq11[idx]) +
                        cy[12] * cz[12] * (fprop12[idx] - feq12[idx]) + cy[13] * cz[13] * (fprop13[idx] - feq13[idx]) +
                        cy[14] * cz[14] * (fprop14[idx] - feq14[idx]) + cy[15] * cz[15] * (fprop15[idx] - feq15[idx]) +
                        cy[16] * cz[16] * (fprop16[idx] - feq16[idx]) + cy[17] * cz[17] * (fprop17[idx] - feq17[idx]) +
                        cy[18] * cz[18] * (fprop18[idx] - feq18[idx]));

        node_Syy[idx] = factor * (cy[0] * cy[0] * (fprop0[idx] - feq0[idx]) + cy[1] * cy[1] * (fprop1[idx] - feq1[idx]) +
                        cy[2] * cy[2] * (fprop2[idx] - feq2[idx]) + cy[3] * cy[3] * (fprop3[idx] - feq3[idx]) +
                        cy[4] * cy[4] * (fprop4[idx] - feq4[idx]) + cy[5] * cy[5] * (fprop5[idx] - feq5[idx]) +
                        cy[6] * cy[6] * (fprop6[idx] - feq6[idx]) + cy[7] * cy[7] * (fprop7[idx] - feq7[idx]) +
                        cy[8] * cy[8] * (fprop8[idx] - feq8[idx]) + cy[9] * cy[9] * (fprop9[idx] - feq9[idx]) +
                        cy[10] * cy[10] * (fprop10[idx] - feq10[idx]) + cy[11] * cy[11] * (fprop11[idx] - feq11[idx]) +
                        cy[12] * cy[12] * (fprop12[idx] - feq12[idx]) + cy[13] * cy[13] * (fprop13[idx] - feq13[idx]) +
                        cy[14] * cy[14] * (fprop14[idx] - feq14[idx]) + cy[15] * cy[15] * (fprop15[idx] - feq15[idx]) +
                        cy[16] * cy[16] * (fprop16[idx] - feq16[idx]) + cy[17] * cy[17] * (fprop17[idx] - feq17[idx]) +
                        cy[18] * cy[18] * (fprop18[idx] - feq18[idx]));

        node_Szx[idx] = factor * (cz[0] * cx[0] * (fprop0[idx] - feq0[idx]) + cz[1] * cx[1] * (fprop1[idx] - feq1[idx]) +
                        cz[2] * cx[2] * (fprop2[idx] - feq2[idx]) + cz[3] * cx[3] * (fprop3[idx] - feq3[idx]) +
                        cz[4] * cx[4] * (fprop4[idx] - feq4[idx]) + cz[5] * cx[5] * (fprop5[idx] - feq5[idx]) +
                        cz[6] * cx[6] * (fprop6[idx] - feq6[idx]) + cz[7] * cx[7] * (fprop7[idx] - feq7[idx]) +
                        cz[8] * cx[8] * (fprop8[idx] - feq8[idx]) + cz[9] * cx[9] * (fprop9[idx] - feq9[idx]) +
                        cz[10] * cx[10] * (fprop10[idx] - feq10[idx]) + cz[11] * cx[11] * (fprop11[idx] - feq11[idx]) +
                        cz[12] * cx[12] * (fprop12[idx] - feq12[idx]) + cz[13] * cx[13] * (fprop13[idx] - feq13[idx]) +
                        cz[14] * cx[14] * (fprop14[idx] - feq14[idx]) + cz[15] * cx[15] * (fprop15[idx] - feq15[idx]) +
                        cz[16] * cx[16] * (fprop16[idx] - feq16[idx]) + cz[17] * cx[17] * (fprop17[idx] - feq17[idx]) +
                        cz[18] * cx[18] * (fprop18[idx] - feq18[idx]));

        node_Szy[idx] = factor * (cz[0] * cy[0] * (fprop0[idx] - feq0[idx]) + cz[1] * cy[1] * (fprop1[idx] - feq1[idx]) +
                        cz[2] * cy[2] * (fprop2[idx] - feq2[idx]) + cz[3] * cy[3] * (fprop3[idx] - feq3[idx]) +
                        cz[4] * cy[4] * (fprop4[idx] - feq4[idx]) + cz[5] * cy[5] * (fprop5[idx] - feq5[idx]) +
                        cz[6] * cy[6] * (fprop6[idx] - feq6[idx]) + cz[7] * cy[7] * (fprop7[idx] - feq7[idx]) +
                        cz[8] * cy[8] * (fprop8[idx] - feq8[idx]) + cz[9] * cy[9] * (fprop9[idx] - feq9[idx]) +
                        cz[10] * cy[10] * (fprop10[idx] - feq10[idx]) + cz[11] * cy[11] * (fprop11[idx] - feq11[idx]) +
                        cz[12] * cy[12] * (fprop12[idx] - feq12[idx]) + cz[13] * cy[13] * (fprop13[idx] - feq13[idx]) +
                        cz[14] * cy[14] * (fprop14[idx] - feq14[idx]) + cz[15] * cy[15] * (fprop15[idx] - feq15[idx]) +
                        cz[16] * cy[16] * (fprop16[idx] - feq16[idx]) + cz[17] * cy[17] * (fprop17[idx] - feq17[idx]) +
                        cz[18] * cy[18] * (fprop18[idx] - feq18[idx]));

        node_Szz[idx] = factor * (cz[0] * cz[0] * (fprop0[idx] - feq0[idx]) + cz[1] * cz[1] * (fprop1[idx] - feq1[idx]) +
                        cz[2] * cz[2] * (fprop2[idx] - feq2[idx]) + cz[3] * cz[3] * (fprop3[idx] - feq3[idx]) +
                        cz[4] * cz[4] * (fprop4[idx] - feq4[idx]) + cz[5] * cz[5] * (fprop5[idx] - feq5[idx]) +
                        cz[6] * cz[6] * (fprop6[idx] - feq6[idx]) + cz[7] * cz[7] * (fprop7[idx] - feq7[idx]) +
                        cz[8] * cz[8] * (fprop8[idx] - feq8[idx]) + cz[9] * cz[9] * (fprop9[idx] - feq9[idx]) +
                        cz[10] * cz[10] * (fprop10[idx] - feq10[idx]) + cz[11] * cz[11] * (fprop11[idx] - feq11[idx]) +
                        cz[12] * cz[12] * (fprop12[idx] - feq12[idx]) + cz[13] * cz[13] * (fprop13[idx] - feq13[idx]) +
                        cz[14] * cz[14] * (fprop14[idx] - feq14[idx]) + cz[15] * cz[15] * (fprop15[idx] - feq15[idx]) +
                        cz[16] * cz[16] * (fprop16[idx] - feq16[idx]) + cz[17] * cz[17] * (fprop17[idx] - feq17[idx]) +
                        cz[18] * cz[18] * (fprop18[idx] - feq18[idx]));




    }
}
__global__ void calculate_DMag_kernel(double *node_DMag, double *node_Sxx, double *node_Sxy, double *node_Sxz, 
                                       double *node_Syx, double *node_Syy, double *node_Syz, double *node_Szx, 
                                       double *node_Szy, double *node_Szz, int NDIM)
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM) {
        node_DMag[idx] = node_Sxx[idx] * node_Sxx[idx] +
                         node_Sxy[idx] * node_Sxy[idx] +
                         node_Sxz[idx] * node_Sxz[idx] +
                         node_Syx[idx] * node_Syx[idx] +
                         node_Syy[idx] * node_Syy[idx] +
                         node_Syz[idx] * node_Syz[idx] +
                         node_Szx[idx] * node_Szx[idx] +
                         node_Szy[idx] * node_Szy[idx] +
                         node_Szz[idx] * node_Szz[idx];
    }
}



__global__ void calculate_node_mu_kernel(double NU_0, double NU_INF, double LAMBDA, double INDEX_A, double POWERLAW_INDEX, 
                                   double *node_DMag, double *node_NU, double *node_OMEGA, double *node_TAU, int NDIM)
{
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;

    if (idx < NDIM) {
        // Calculate kinematic viscosity (nu)
        node_NU[idx] = NU_INF + (NU_0 - NU_INF) * pow(1.0 + pow(LAMBDA * (2.0 * sqrt(node_DMag[idx])), INDEX_A), 
                                                       ((POWERLAW_INDEX - 1.0) / INDEX_A));
        
        // Calculate omega
        node_OMEGA[idx] = 1.0 / ((6.0 * node_NU[idx] + 1.0) / 2.0);
        
        node_TAU[idx] = 1.0/node_OMEGA[idx]; 
    }
}






// End carreaue 



// Start Squirmer: 




__global__ void calculate_squirmer_orientation_kernel(double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez, double *particle_Wx, double *particle_Wy, double *particle_Wz)
{

 int idx = threadIdx.x + blockIdx.x * blockDim.x;

 
	if (idx < 1)
	{
       
     

                double squirmer_ex = SQUIRMER_Ex[idx];
		double squirmer_ey = SQUIRMER_Ey[idx];
		double squirmer_ez = SQUIRMER_Ez[idx];


		
		double Tx = (particle_Wy[idx]*squirmer_ez - particle_Wz[idx]*squirmer_ey);
		double Ty = - (particle_Wx[idx]*squirmer_ez - particle_Wz[idx]*squirmer_ex);
		double Tz = (particle_Wx[idx]*squirmer_ey - particle_Wy[idx]*squirmer_ex);
		
		
		double DT = 1.0; 
		double A1 = DT*DT;
		double B1 = 2.0*DT + 2.0*DT*DT*(Tx*squirmer_ex + Ty*squirmer_ey + Tz*squirmer_ez);
		double C1 = 2.0*DT*(Tx*squirmer_ex + Ty*squirmer_ey + Tz*squirmer_ez) + DT*DT*(Tx*Tx + Ty*Ty + Tz*Tz);
		
		double Lag_Mult = (- B1 + sqrt(B1*B1 - 4.0*A1*C1))/(2.0*A1);  
		
		SQUIRMER_Ex[idx] = squirmer_ex + (Tx + Lag_Mult*squirmer_ex)*DT;
		SQUIRMER_Ey[idx] = squirmer_ey + (Ty + Lag_Mult*squirmer_ey)*DT;
		SQUIRMER_Ez[idx] = squirmer_ez + (Tz + Lag_Mult*squirmer_ez)*DT;
 	
 	
 	}

}


// Next : Calculate: phi_node_Vx,u,z for squirmer, Update in rigidbody motion and in the forcing. 
// phi_node_Vx_surf, phi_node_Vy_surf, phi_node_Vz_surf
// 


__global__ void calculate_squirmer_surf_velocity_components_kernel(double *node_phi, double *DX, double *DY, double *DZ, 
                                             double *SQUIRMER_Ex, double *SQUIRMER_Ey, double *SQUIRMER_Ez, 
                                             double *phi_node_squirmer_VxSURF, double *phi_node_squirmer_VySURF, double *phi_node_squirmer_VzSURF,  
                                             double SQUIRMER_B1, double SQUIRMER_BETA, double m, double RADIUS, int NDIM)
                                              {
                                             
   
    unsigned int ix = threadIdx.x + blockIdx.x * blockDim.x;
    unsigned int idx = ix;
    if (idx < NDIM)                                                             
        {
        
        // Step 1: Compute dx, dy, dz 
        double r = sqrt(DX[idx] * DX[idx] + DY[idx] * DY[idx] + DZ[idx] * DZ[idx]);
        double dx = DX[idx] / r;
        double dy = DY[idx] / r;
        double dz = DZ[idx] / r;

        // Step 2: Compute f(r) for term 1 and term 2.
        double f_r1 = pow(r / RADIUS, m) - pow(r / RADIUS, m + 1.0);
        double f_r2 = (m + 3.0) * pow(r / RADIUS, m + 1.0) - (m + 2.0) * pow(r / RADIUS, m);

        // Step 3: Compute (E · X)
        double ExDx = SQUIRMER_Ex[0] * dx;
        double EyDy = SQUIRMER_Ey[0] * dy;
        double EzDz = SQUIRMER_Ez[0] * dz;
        double EdotX = ExDx + EyDy + EzDz;

        // Step 4: Compute the velocity components 
         
         
         //node_phi[idx] *
         
		phi_node_squirmer_VxSURF[idx] =  node_phi[idx] *(
  		  f_r1 * SQUIRMER_B1 * ((1.0 + EdotX) + SQUIRMER_BETA * (3.0 * pow(EdotX, 2.0) - 1.0)) * dx +
  		  f_r2 * SQUIRMER_B1 * ((1.0 + SQUIRMER_BETA * EdotX) * (EdotX * dx - SQUIRMER_Ex[0]))
		);

		phi_node_squirmer_VySURF[idx] =  node_phi[idx] *(
 		   f_r1 * SQUIRMER_B1 * ((1.0 + EdotX) + SQUIRMER_BETA * (3.0 * pow(EdotX, 2.0) - 1.0)) * dy +
  		  f_r2 * SQUIRMER_B1 * ((1.0 + SQUIRMER_BETA * EdotX) * (EdotX * dy - SQUIRMER_Ey[0]))
		);

		phi_node_squirmer_VzSURF[idx] = node_phi[idx] *(
   		 f_r1 * SQUIRMER_B1 * ((1.0 + EdotX) + SQUIRMER_BETA * (3.0 * pow(EdotX, 2.0) - 1.0)) * dz +
   		 f_r2 * SQUIRMER_B1 * ((1.0 + SQUIRMER_BETA * EdotX) * (EdotX * dz - SQUIRMER_Ez[0]))
		);

  		  }
	}






// End Squirmer : 














