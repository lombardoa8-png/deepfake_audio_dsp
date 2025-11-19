#ifndef DEEPFAKE_AUDIO_DSP_H
#define DEEPFAKE_AUDIO_DSP_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

int get_dsp_blocks(void **params_struct, int *struct_size);
int extract_features(const float *signal, size_t signal_len,
                     float *out_features, size_t out_features_len);

#ifdef __cplusplus
}
#endif

#endif
