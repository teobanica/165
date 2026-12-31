// Optional CUDA cross-check of the three-letter enumeration in turns.py.
#include <cstdio>
#include <cuda_runtime.h>
#define CHECK(call) do { cudaError_t err = (call); if (err != cudaSuccess) { fprintf(stderr, "%s\n", cudaGetErrorString(err)); return 1; } } while (0)
__global__ void count_turns(int n, unsigned *c) {
    unsigned j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= (1u << (n-2))) return;
    int x=1, a=1, b=-1;
    unsigned mask=1+2*j;
    for (int i=2; i<n; ++i) {
        x=(x+2-((mask>>(i-1))&1))%3;
        if (x==0) a+=1-2*(i&1);
        if (x==1) b+=1-2*(i&1);
    }
    if (!x) return;
    atomicAdd(c, 1u);
    if (a || b) return;
    atomicAdd(c+1, 1u);
    if (x==2) mask|=1u<<(n-1);
    unsigned full=(1u<<n)-1, rev=__brev(mask)>>(32-n), u=mask;
    for(int t=0; t<n; ++t) {
        if(rev==mask || rev==(mask^full)) return;
        if(t && (u==mask || u==(mask^full))) return;
        u=((u<<1)&full)+(u>>(n-1));
        rev=((rev<<1)&full)+(rev>>(n-1));
    }
    atomicAdd(c+2, 1u);
}
int main() {
    cudaDeviceProp prop;
    CHECK(cudaGetDeviceProperties(&prop,0));
    int rt,dr;
    CHECK(cudaRuntimeGetVersion(&rt));
    CHECK(cudaDriverGetVersion(&dr));
    unsigned *c, row[3];
    CHECK(cudaMalloc(&c, sizeof(row)));
    printf("{\"backend\":\"cuda\",\"gpu\":\"%s\",\"runtime\":%d,\"driver\":%d,\"threads\":128,\"rows\":[",prop.name,rt,dr);
    for(int n=4;n<=24;n+=2){
        CHECK(cudaMemset(c,0,sizeof(row)));
        count_turns<<<((1u<<(n-2))+127)/128,128>>>(n,c);
        CHECK(cudaGetLastError());
        CHECK(cudaDeviceSynchronize());
        CHECK(cudaMemcpy(row,c,sizeof(row),cudaMemcpyDeviceToHost));
        printf("%s[%d,%u,%u,%u]",n==4?"":",",n,row[0],row[1],row[2]);
    }
    CHECK(cudaFree(c));
    printf("]}\n");
    return 0;
}
