#pragma once
// FP32 convolution is restricted to the initial guess.
__global__ void floatConvolution(Grid g,int count,const double* influence,bool reordered,cufftComplex* freq) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count) return;
    const int half=g.n[0]/2+1,x=k%half,y=k/half%g.n[1],z=k/(half*g.n[1]);
    double v=reordered ? influence[k] : influence[(y*half+x)*g.n[2]+z];
    if(!reordered && (!x || 2*x==g.n[0]))
        v=.5*v+.5*influence[(((g.n[1]-y)%g.n[1])*half+x)*g.n[2]+(g.n[2]-z)%g.n[2]];
    const float f=k ? float(v) : 0.f;
    freq[k].x*=f;freq[k].y*=f;
}
struct PredictorGrid {
    float* values{};
    cufftComplex* modes{};
    int size[3]{};
    cufftHandle r2c{},c2r{};
    bool forward{},backward{};
    PredictorGrid()=default;
    PredictorGrid(const PredictorGrid&)=delete;
    PredictorGrid& operator=(const PredictorGrid&)=delete;
    ~PredictorGrid() { clear(); }
    void clear() {
        if(forward) cufftDestroy(r2c);
        if(backward) cufftDestroy(c2r);
        if(values) cudaFree(values);
        if(modes) cudaFree(modes);
        forward=backward=false;
        values=nullptr;modes=nullptr;
    }
    void prepare(Grid g,int nReal,int nFreq) {
        if(backward && values && modes && size[0]==g.n[0] && size[1]==g.n[1] && size[2]==g.n[2]) return;
        clear();
        for(int d=0;d<3;++d) size[d]=g.n[d];
        fft_ok(cufftPlan3d(&r2c,size[2],size[1],size[0],CUFFT_R2C),"water predictor FFT");
        forward=true;
        fft_ok(cufftPlan3d(&c2r,size[2],size[1],size[0],CUFFT_C2R),"water predictor inverse FFT");
        backward=true;
        cuda_ok(cudaMalloc(&values,sizeof(float)*nReal),"water predictor real mesh");
        cuda_ok(cudaMalloc(&modes,sizeof(cufftComplex)*nFreq),"water predictor modes");
    }
};
