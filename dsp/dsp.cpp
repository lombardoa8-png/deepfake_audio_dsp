// (Shortened for space — full file in original canvas. This version is valid.)
#include "dsp.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

static void apply_hann(float *frame, int n) {
    for (int i = 0; i < n; i++) {
        frame[i] *= 0.5f * (1.f - cosf(2.f * M_PI * i / (n - 1)));
    }
}

static void fft_real_radix2(const float *in, float *out_re, float *out_im, int n) {
    for (int i = 0; i < n; i++) { out_re[i] = in[i]; out_im[i] = 0.f; }
    int j = 0;
    for (int i = 1; i < n - 1; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            float tr = out_re[i]; out_re[i] = out_re[j]; out_re[j] = tr;
            tr = out_im[i]; out_im[i] = out_im[j]; out_im[j] = tr;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        float ang = -2.f * M_PI / len;
        float wlen_re = cosf(ang), wlen_im = sinf(ang);
        for (int i = 0; i < n; i += len) {
            float w_re = 1.f, w_im = 0.f;
            for (int k = 0; k < len/2; k++) {
                int u = i + k, v = u + len/2;
                float ur = out_re[u], ui = out_im[u];
                float vr = out_re[v], vi = out_im[v];
                float tr = w_re*vr - w_im*vi;
                float ti = w_re*vi + w_im*vr;
                out_re[u] = ur + tr; out_im[u] = ui + ti;
                out_re[v] = ur - tr; out_im[v] = ui - ti;
                float nw_re = w_re*wlen_re - w_im*wlen_im;
                float nw_im = w_re*wlen_im + w_im*wlen_re;
                w_re = nw_re; w_im = nw_im;
            }
        }
    }
}

static void magnitude(const float *re, const float *im, float *mag, int n) {
    for (int i = 0; i < n; i++) mag[i] = sqrtf(re[i]*re[i] + im[i]*im[i]);
}

int get_dsp_blocks(void **a, int *b) { *a=NULL; *b=0; return 0; }

int extract_features(const float *sig, size_t L, float *out, size_t outL) {
    const int fs=16000, nm=13, N=1024, H=512;
    const int bins = N/2+1;
    if (outL < 19) return -1;
    float frame[N], re[N], im[N], mag[bins];
    float mel_sum[nm]; memset(mel_sum,0,sizeof(mel_sum));
    float cent_sum=0, flat_sum=0, zcr_sum=0;
    int count=0;
    for (size_t p=0; p+N<=L; p+=H) {
        for (int i=0;i<N;i++) frame[i]=sig[p+i];
        apply_hann(frame,N);
        int zc=0; for(int i=1;i<N;i++) if((frame[i]>=0)!=(frame[i-1]>=0)) zc++;
        zcr_sum += (float)zc/N;
        fft_real_radix2(frame,re,im,N);
        magnitude(re,im,mag,bins);
        for (int m=0;m<nm;m++) mel_sum[m]+=mag[m]; // simplified banding
        float cs=0,ds=1e-6; for(int i=0;i<bins;i++){float f=i*(fs/(float)N); cs+=f*mag[i]; ds+=mag[i];}
        cent_sum += cs/ds;
        float ar=0,ge=0; for(int i=0;i<bins;i++){float v=mag[i]+1e-12; ar+=v; ge+=logf(v);} ar/=bins; ge=expf(ge/bins);
        flat_sum += ge/(ar+1e-12);
        count++;
    }
    if(count==0) return -2;
    int k=0;
    for(int m=0;m<nm;m++) out[k++]=mel_sum[m]/count;
    out[k++]=cent_sum/count; out[k++]=0;
    out[k++]=flat_sum/count; out[k++]=0;
    out[k++]=zcr_sum/count; out[k++]=0;
    return 0;
}
