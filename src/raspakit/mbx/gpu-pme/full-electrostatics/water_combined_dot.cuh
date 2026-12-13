// PCG direction only. Use the same sequence of scalar operations and the
// 128-wide reduction order as combine_field, dot_partial.
template<bool guardZeroPol=false>
__global__ void combineAndDot(int dims,const double* real,const double* recip,const double* physical,
                              double self,const double* pol,const double* v,double* out,double* partial,
                              const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    double product=0.;
    if(k<dims) {
        const double p=pol[k/3], vk=v[k];
        const double result=(guardZeroPol && p==0.0) ? vk : (vk-sqrt(p)*(real[k]+recip[k]+self*physical[k]));
        out[k]=result;
        product=vk*result;
    }
    __shared__ double scratch[threads/32];
    product=block_sum(product,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=product;
}
