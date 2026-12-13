// PCG direction only. Use the same sequence of scalar operations and the
// 128-wide reduction order as combine_field, dot_partial.
__global__ void combineAndDot(int dims,const double* real,const double* recip,const double* physical,
                              double self,const double* pol,const double* v,double* out,double* partial) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    double product=0.;
    if(k<dims) {
        const double result=v[k]-sqrt(pol[k/3])*(real[k]+recip[k]+self*physical[k]);
        out[k]=result;
        product=v[k]*result;
    }
    __shared__ double scratch[threads/32];
    product=block_sum(product,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=product;
}
