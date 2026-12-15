# GLMM refit tables (subclass key)

Fixed effects on the logit scale (Wald 95% CI); contrasts as odds ratios (delta-method 95% CI). Stars as in Figure 2: *** p<0.001, ** p<0.01, * p<0.05, ns.

## human: fixed effects

| term | published est [95% CI] p | H0 est [95% CI] p | H1 est [95% CI] p | H2 est [95% CI] p |
|---|---|---|---|---|
| (Intercept) | 2.689 [2.203, 3.174] 1.8e-27 *** | 2.689 [2.203, 3.174] 1.8e-27 *** | 2.693 [2.208, 3.179] 1.5e-27 *** | 2.862 [2.346, 3.379] 1.8e-27 *** |
| cutoff0.05 | -0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.010, 0.010] 1 ns |
| cutoff0.1 | 0.000 [-0.012, 0.012] 1 ns | 0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.010, 0.010] 1 ns |
| cutoff0.15 | 0.000 [-0.012, 0.012] 1 ns | 0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.012, 0.012] 1 ns | -0.000 [-0.010, 0.010] 1 ns |
| cutoff0.2 | -0.000 [-0.012, 0.012] 0.97 ns | -0.000 [-0.012, 0.012] 0.97 ns | -0.000 [-0.012, 0.012] 0.97 ns | -0.000 [-0.010, 0.010] 0.97 ns |
| cutoff0.25 | -0.001 [-0.014, 0.011] 0.81 ns | -0.001 [-0.014, 0.011] 0.81 ns | -0.001 [-0.014, 0.011] 0.81 ns | -0.002 [-0.012, 0.009] 0.77 ns |
| cutoff0.5 | -0.110 [-0.122, -0.098] 5e-73 *** | -0.110 [-0.122, -0.098] 5e-73 *** | -0.110 [-0.122, -0.098] 1.5e-73 *** | -0.117 [-0.127, -0.107] 1.6e-115 *** |
| cutoff0.75 | -0.834 [-0.845, -0.823] 0 *** | -0.834 [-0.845, -0.823] 0 *** | -0.835 [-0.846, -0.824] 0 *** | -0.875 [-0.884, -0.865] 0 *** |
| disease_statedisease **(star change)** | -0.063 [-0.066, -0.059] 3.4e-294 *** | -0.063 [-0.066, -0.059] 3.4e-294 *** | -0.063 [-0.066, -0.060] 1.1e-295 *** | -0.074 [-0.137, -0.010] 0.024 * |
| methodscvi_knn | -0.089 [-0.107, -0.071] 5.2e-22 *** | -0.089 [-0.107, -0.071] 5.2e-22 *** | -0.089 [-0.107, -0.071] 4.8e-22 *** | -0.147 [-0.162, -0.132] 4e-80 *** |
| methodscvi_knn:cutoff0.05 | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.014, 0.014] 1 ns |
| methodscvi_knn:cutoff0.1 | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.017, 0.017] 1 ns | 0.000 [-0.014, 0.014] 1 ns |
| methodscvi_knn:cutoff0.15 | -0.000 [-0.017, 0.017] 0.99 ns | -0.000 [-0.017, 0.017] 0.99 ns | -0.000 [-0.017, 0.017] 1 ns | -0.000 [-0.014, 0.014] 0.99 ns |
| methodscvi_knn:cutoff0.2 | -0.001 [-0.017, 0.016] 0.92 ns | -0.001 [-0.017, 0.016] 0.92 ns | -0.001 [-0.017, 0.016] 0.92 ns | -0.001 [-0.015, 0.013] 0.9 ns |
| methodscvi_knn:cutoff0.25 | -0.002 [-0.019, 0.014] 0.81 ns | -0.002 [-0.019, 0.014] 0.81 ns | -0.002 [-0.019, 0.014] 0.81 ns | -0.002 [-0.016, 0.012] 0.76 ns |
| methodscvi_knn:cutoff0.5 | -0.054 [-0.071, -0.038] 4.8e-11 *** | -0.054 [-0.071, -0.038] 4.8e-11 *** | -0.054 [-0.070, -0.038] 5.4e-11 *** | -0.053 [-0.067, -0.040] 1.8e-14 *** |
| methodscvi_knn:cutoff0.75 | 0.190 [0.175, 0.205] 5.5e-132 *** | 0.190 [0.175, 0.205] 5.5e-132 *** | 0.190 [0.175, 0.205] 4e-132 *** | 0.206 [0.194, 0.219] 3.3e-221 *** |
| methodscvi_rf | 0.141 [0.122, 0.160] 6.2e-49 *** | 0.141 [0.122, 0.160] 6.2e-49 *** | 0.141 [0.122, 0.160] 3.5e-49 *** | 0.117 [0.101, 0.132] 2.7e-48 *** |
| methodscvi_rf:cutoff0.05 | 0.000 [-0.018, 0.018] 1 ns | 0.000 [-0.018, 0.018] 1 ns | 0.000 [-0.018, 0.018] 1 ns | 0.000 [-0.015, 0.015] 1 ns |
| methodscvi_rf:cutoff0.1 | -0.000 [-0.018, 0.018] 1 ns | -0.000 [-0.018, 0.018] 1 ns | 0.000 [-0.018, 0.018] 1 ns | 0.000 [-0.015, 0.015] 1 ns |
| methodscvi_rf:cutoff0.15 | -0.001 [-0.018, 0.017] 0.93 ns | -0.001 [-0.018, 0.017] 0.93 ns | -0.001 [-0.018, 0.017] 0.92 ns | -0.001 [-0.015, 0.014] 0.93 ns |
| methodscvi_rf:cutoff0.2 | -0.013 [-0.031, 0.004] 0.14 ns | -0.013 [-0.031, 0.004] 0.14 ns | -0.014 [-0.031, 0.004] 0.13 ns | -0.013 [-0.028, 0.002] 0.085 ns |
| methodscvi_rf:cutoff0.25 | -0.055 [-0.073, -0.038] 5.9e-10 *** | -0.055 [-0.073, -0.038] 5.9e-10 *** | -0.056 [-0.073, -0.038] 4.2e-10 *** | -0.058 [-0.073, -0.043] 9e-15 *** |
| methodscvi_rf:cutoff0.5 | -0.678 [-0.695, -0.662] 0 *** | -0.678 [-0.695, -0.662] 0 *** | -0.679 [-0.696, -0.663] 0 *** | -0.730 [-0.744, -0.716] 0 *** |
| methodscvi_rf:cutoff0.75 | -1.150 [-1.166, -1.135] 0 *** | -1.150 [-1.166, -1.135] 0 *** | -1.151 [-1.167, -1.136] 0 *** | -1.212 [-1.225, -1.199] 0 *** |
| referenceDissection Anterior cingulate cortex ACC | -0.062 [-0.077, -0.047] 3.4e-16 *** | -0.062 [-0.077, -0.047] 3.4e-16 *** | -0.067 [-0.082, -0.052] 6.8e-19 *** | -0.066 [-0.078, -0.053] 4.7e-25 *** |
| referenceDissection Anterior cingulate cortex ACC:methodscvi_knn | -0.173 [-0.193, -0.153] 2.4e-64 *** | -0.173 [-0.193, -0.153] 2.4e-64 *** | -0.172 [-0.192, -0.152] 5.6e-64 *** | -0.174 [-0.191, -0.158] 6.1e-93 *** |
| referenceDissection Anterior cingulate cortex ACC:methodscvi_rf | -0.036 [-0.057, -0.016] 0.00049 *** | -0.036 [-0.057, -0.016] 0.00049 *** | -0.035 [-0.055, -0.015] 0.00074 *** | -0.049 [-0.066, -0.032] 1.6e-08 *** |
| referenceDissection Dorsolateral prefrontal cortex DFC | -0.884 [-0.897, -0.870] 0 *** | -0.884 [-0.897, -0.870] 0 *** | -1.026 [-1.042, -1.011] 0 *** | -1.066 [-1.079, -1.053] 0 *** |
| referenceDissection Dorsolateral prefrontal cortex DFC:methodscvi_knn | -0.007 [-0.025, 0.011] 0.45 ns | -0.007 [-0.025, 0.011] 0.45 ns | -0.009 [-0.028, 0.009] 0.32 ns | 0.013 [-0.003, 0.028] 0.11 ns |
| referenceDissection Dorsolateral prefrontal cortex DFC:methodscvi_rf | 0.129 [0.110, 0.148] 5.6e-42 *** | 0.129 [0.110, 0.148] 5.6e-42 *** | 0.131 [0.112, 0.150] 2.2e-43 *** | 0.116 [0.100, 0.131] 1.8e-48 *** |
| referenceDissection Primary auditory cortexA1 | -0.067 [-0.082, -0.052] 6.4e-19 *** | -0.067 [-0.082, -0.052] 6.4e-19 *** | -0.067 [-0.082, -0.052] 6e-19 *** | -0.071 [-0.084, -0.059] 1.6e-29 *** |
| referenceDissection Primary auditory cortexA1:methodscvi_knn | 0.052 [0.032, 0.072] 5.1e-07 *** | 0.052 [0.032, 0.072] 5.1e-07 *** | 0.052 [0.032, 0.072] 4.8e-07 *** | 0.046 [0.029, 0.063] 1.1e-07 *** |
| referenceDissection Primary auditory cortexA1:methodscvi_rf | 0.012 [-0.008, 0.033] 0.24 ns | 0.012 [-0.008, 0.033] 0.24 ns | 0.012 [-0.008, 0.033] 0.23 ns | 0.004 [-0.013, 0.021] 0.68 ns |
| referenceDissection Primary somatosensory cortex S1 | -0.084 [-0.099, -0.069] 1.3e-28 *** | -0.084 [-0.099, -0.069] 1.3e-28 *** | -0.084 [-0.099, -0.069] 1.2e-28 *** | -0.082 [-0.094, -0.069] 2.8e-38 *** |
| referenceDissection Primary somatosensory cortex S1:methodscvi_knn | 0.006 [-0.014, 0.026] 0.58 ns | 0.006 [-0.014, 0.026] 0.58 ns | 0.006 [-0.014, 0.026] 0.58 ns | 0.007 [-0.010, 0.024] 0.42 ns |
| referenceDissection Primary somatosensory cortex S1:methodscvi_rf | 0.021 [0.001, 0.041] 0.044 * | 0.021 [0.001, 0.041] 0.044 * | 0.021 [0.001, 0.042] 0.043 * | 0.019 [0.002, 0.036] 0.028 * |
| referenceDissection Primary visual cortexV1 **(star change)** | -0.017 [-0.032, -0.002] 0.025 * | -0.017 [-0.032, -0.002] 0.025 * | -0.017 [-0.032, -0.002] 0.026 * | -0.026 [-0.038, -0.013] 4.9e-05 *** |
| referenceDissection Primary visual cortexV1:methodscvi_knn | -0.197 [-0.217, -0.177] 5.8e-83 *** | -0.197 [-0.217, -0.177] 5.8e-83 *** | -0.197 [-0.217, -0.177] 2.9e-83 *** | -0.183 [-0.200, -0.167] 4.7e-102 *** |
| referenceDissection Primary visual cortexV1:methodscvi_rf | -0.129 [-0.149, -0.109] 6.4e-36 *** | -0.129 [-0.149, -0.109] 6.4e-36 *** | -0.129 [-0.149, -0.109] 5.3e-36 *** | -0.138 [-0.155, -0.121] 6.1e-58 *** |
| referenceHuman Multiple Cortical Areas SMART-seq | -0.362 [-0.376, -0.348] 0 *** | -0.362 [-0.376, -0.348] 0 *** | -0.379 [-0.393, -0.365] 0 *** | -0.383 [-0.395, -0.371] 0 *** |
| referenceHuman Multiple Cortical Areas SMART-seq:methodscvi_knn | -0.382 [-0.401, -0.363] 0 *** | -0.382 [-0.401, -0.363] 0 *** | -0.386 [-0.405, -0.367] 0 *** | -0.377 [-0.392, -0.361] 0 *** |
| referenceHuman Multiple Cortical Areas SMART-seq:methodscvi_rf | -0.164 [-0.183, -0.145] 2.3e-63 *** | -0.164 [-0.183, -0.145] 2.3e-63 *** | -0.164 [-0.183, -0.145] 2.1e-63 *** | -0.184 [-0.200, -0.168] 6e-112 *** |
| referenceSingle-nucleus transcriptome data from the dlPFC | -0.430 [-0.444, -0.416] 0 *** | -0.430 [-0.444, -0.416] 0 *** | -0.571 [-0.586, -0.555] 0 *** | -0.585 [-0.598, -0.572] 0 *** |
| referenceSingle-nucleus transcriptome data from the dlPFC:methodscvi_knn | 0.121 [0.101, 0.140] 1.7e-34 *** | 0.121 [0.101, 0.140] 1.7e-34 *** | 0.123 [0.104, 0.142] 8.6e-36 *** | 0.146 [0.129, 0.162] 1.2e-69 *** |
| referenceSingle-nucleus transcriptome data from the dlPFC:methodscvi_rf | -0.005 [-0.024, 0.015] 0.64 ns | -0.005 [-0.024, 0.015] 0.64 ns | -0.004 [-0.024, 0.015] 0.67 ns | -0.003 [-0.019, 0.013] 0.72 ns |
| referenceWhole Taxonomy - DLPFC Seattle Alzheimers Disease Atlas SEA-AD | 0.051 [0.036, 0.067] 2.3e-11 *** | 0.051 [0.036, 0.067] 2.3e-11 *** | -0.087 [-0.103, -0.070] 6.3e-25 *** | -0.092 [-0.106, -0.079] 6e-39 *** |
| referenceWhole Taxonomy - DLPFC Seattle Alzheimers Disease Atlas SEA-AD:methodscvi_knn | -0.200 [-0.220, -0.180] 1.4e-83 *** | -0.200 [-0.220, -0.180] 1.4e-83 *** | -0.199 [-0.219, -0.179] 7.4e-83 *** | -0.192 [-0.209, -0.175] 8.5e-109 *** |
| referenceWhole Taxonomy - DLPFC Seattle Alzheimers Disease Atlas SEA-AD:methodscvi_rf | 0.100 [0.080, 0.121] 3.4e-21 *** | 0.100 [0.080, 0.121] 3.4e-21 *** | 0.099 [0.079, 0.120] 8.5e-21 *** | 0.107 [0.089, 0.124] 2.6e-33 *** |
| referenceWhole Taxonomy - MTG Seattle Alzheimers Disease Atlas SEA-AD | 0.000 [-0.015, 0.015] 0.96 ns | 0.000 [-0.015, 0.015] 0.96 ns | -0.005 [-0.020, 0.010] 0.49 ns | -0.006 [-0.019, 0.006] 0.34 ns |
| referenceWhole Taxonomy - MTG Seattle Alzheimers Disease Atlas SEA-AD:methodscvi_knn **(star change)** | -0.019 [-0.039, 0.001] 0.069 ns | -0.019 [-0.039, 0.001] 0.069 ns | -0.019 [-0.039, 0.002] 0.072 ns | -0.022 [-0.039, -0.005] 0.01 * |
| referenceWhole Taxonomy - MTG Seattle Alzheimers Disease Atlas SEA-AD:methodscvi_rf | 0.095 [0.074, 0.116] 3.1e-19 *** | 0.095 [0.074, 0.116] 3.1e-19 *** | 0.096 [0.075, 0.116] 1.5e-19 *** | 0.108 [0.090, 0.125] 3.3e-34 *** |
| referencewhole cortex | -0.785 [-0.799, -0.771] 0 *** | -0.785 [-0.799, -0.771] 0 *** | -0.944 [-0.959, -0.928] 0 *** | -0.985 [-0.998, -0.972] 0 *** |
| referencewhole cortex:methodscvi_knn | 0.318 [0.299, 0.337] 5.2e-240 *** | 0.318 [0.299, 0.337] 5.2e-240 *** | 0.318 [0.299, 0.337] 2.8e-240 *** | 0.351 [0.335, 0.366] 0 *** |
| referencewhole cortex:methodscvi_rf | 0.513 [0.494, 0.532] 0 *** | 0.513 [0.494, 0.532] 0 *** | 0.513 [0.494, 0.532] 0 *** | 0.545 [0.529, 0.561] 0 *** |
| region_matchTRUE **(star change)** | -0.018 [-0.036, 0.001] 0.063 ns | -0.018 [-0.036, 0.001] 0.063 ns | 0.159 [0.151, 0.166] 0 *** | 0.162 [0.155, 0.169] 0 *** |
| sexNone | -1.203 [-2.232, -0.174] 0.022 * | -1.203 [-2.232, -0.174] 0.022 * | -1.207 [-2.236, -0.178] 0.022 * | -1.293 [-2.388, -0.199] 0.021 * |
| sexmale **(star change)** | 0.035 [0.032, 0.039] 3.5e-87 *** | 0.035 [0.032, 0.039] 3.5e-87 *** | 0.035 [0.032, 0.039] 1.4e-87 *** | 0.041 [-0.025, 0.107] 0.23 ns |
| subsample_ref100 | -0.100 [-0.105, -0.096] 0 *** | -0.100 [-0.105, -0.096] 0 *** | -0.101 [-0.105, -0.096] 0 *** | -0.110 [-0.113, -0.106] 0 *** |
| subsample_ref50 | -0.225 [-0.229, -0.221] 0 *** | -0.225 [-0.229, -0.221] 0 *** | -0.225 [-0.229, -0.221] 0 *** | -0.243 [-0.246, -0.239] 0 *** |

## human: Figure 2D/2E contrasts

| term | published est [95% CI] p | H0 est [95% CI] p | H1 est [95% CI] p | H2 est [95% CI] p |
|---|---|---|---|---|
| control / disease **(star change)** | 1.065 [1.061, 1.068] 3.4e-294 *** | 1.065 [1.061, 1.068] 3.4e-294 *** | 1.065 [1.061, 1.068] 1.1e-295 *** | 1.076 [1.010, 1.147] 0.024 * |
| FALSE / TRUE **(star change)** | 1.018 [0.999, 1.037] 0.063 ns | 1.018 [0.999, 1.037] 0.063 ns | 0.853 [0.847, 0.860] 0 *** | 0.850 [0.845, 0.856] 0 *** |
| female / None | 3.331 [1.191, 9.321] 0.057 ns | 3.331 [1.191, 9.321] 0.057 ns | 3.343 [1.194, 9.359] 0.056 ns | 3.645 [1.220, 10.893] 0.054 ns |
| female / male **(star change)** | 0.965 [0.962, 0.969] 0 *** | 0.965 [0.962, 0.969] 0 *** | 0.965 [0.962, 0.969] 0 *** | 0.960 [0.899, 1.026] 0.45 ns |
| male / None | 3.451 [1.234, 9.657] 0.048 * | 3.451 [1.234, 9.657] 0.048 * | 3.464 [1.237, 9.697] 0.047 * | 3.796 [1.271, 11.338] 0.044 * |
| subsample_ref100 / subsample_ref50 | 1.133 [1.129, 1.138] 0 *** | 1.133 [1.129, 1.138] 0 *** | 1.133 [1.129, 1.137] 0 *** | 1.142 [1.138, 1.146] 0 *** |
| subsample_ref500 / subsample_ref100 | 1.106 [1.101, 1.110] 0 *** | 1.106 [1.101, 1.110] 0 *** | 1.106 [1.101, 1.110] 0 *** | 1.116 [1.112, 1.120] 0 *** |
| subsample_ref500 / subsample_ref50 | 1.253 [1.248, 1.258] 0 *** | 1.253 [1.248, 1.258] 0 *** | 1.253 [1.248, 1.258] 0 *** | 1.275 [1.270, 1.279] 0 *** |
| (Human Multiple Cortical Areas SMART-seq scvi_rf) / (Human Multiple Cortical Areas SMART-seq scvi_knn) | 1.565 [1.539, 1.590] 0 *** | 1.565 [1.539, 1.590] 0 *** | 1.572 [1.546, 1.597] 0 *** | 1.578 [1.557, 1.600] 0 *** |
| (Human Multiple Cortical Areas SMART-seq seurat) / (Human Multiple Cortical Areas SMART-seq scvi_knn) | 1.602 [1.576, 1.628] 0 *** | 1.602 [1.576, 1.628] 0 *** | 1.608 [1.582, 1.635] 0 *** | 1.688 [1.665, 1.711] 0 *** |
| (Human Multiple Cortical Areas SMART-seq seurat) / (Human Multiple Cortical Areas SMART-seq scvi_rf) **(star change)** | 1.024 [1.006, 1.041] 0.69 ns | 1.024 [1.006, 1.041] 0.69 ns | 1.023 [1.006, 1.041] 0.72 ns | 1.070 [1.054, 1.085] 3.9e-13 *** |
| (Single-nucleus transcriptome data from the dlPFC scvi_rf) / (Single-nucleus transcriptome data from the dlPFC scvi_knn) | 1.110 [1.092, 1.129] 0 *** | 1.110 [1.092, 1.129] 0 *** | 1.109 [1.090, 1.128] 0 *** | 1.122 [1.106, 1.138] 0 *** |
| (Single-nucleus transcriptome data from the dlPFC seurat) / (Single-nucleus transcriptome data from the dlPFC scvi_knn) **(star change)** | 0.969 [0.953, 0.986] 0.085 ns | 0.969 [0.953, 0.986] 0.085 ns | 0.967 [0.951, 0.983] 0.034 * | 1.001 [0.987, 1.016] 1 ns |
| (Single-nucleus transcriptome data from the dlPFC seurat) / (Single-nucleus transcriptome data from the dlPFC scvi_rf) | 0.873 [0.858, 0.888] 0 *** | 0.873 [0.858, 0.888] 0 *** | 0.872 [0.857, 0.887] 0 *** | 0.892 [0.880, 0.906] 0 *** |
| (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD scvi_rf) / (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD scvi_knn) | 1.699 [1.669, 1.730] 0 *** | 1.699 [1.669, 1.730] 0 *** | 1.697 [1.666, 1.728] 0 *** | 1.754 [1.728, 1.781] 0 *** |
| (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD seurat) / (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD scvi_knn) | 1.335 [1.311, 1.359] 0 *** | 1.335 [1.311, 1.359] 0 *** | 1.334 [1.310, 1.358] 0 *** | 1.403 [1.382, 1.424] 0 *** |
| (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD seurat) / (Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD scvi_rf) | 0.786 [0.771, 0.801] 0 *** | 0.786 [0.771, 0.801] 0 *** | 0.786 [0.771, 0.801] 0 *** | 0.800 [0.787, 0.813] 0 *** |
| (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD scvi_rf) / (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD scvi_knn) | 1.410 [1.385, 1.436] 0 *** | 1.410 [1.385, 1.436] 0 *** | 1.411 [1.386, 1.437] 0 *** | 1.482 [1.460, 1.505] 0 *** |
| (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD seurat) / (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD scvi_knn) | 1.114 [1.094, 1.134] 0 *** | 1.114 [1.094, 1.134] 0 *** | 1.114 [1.094, 1.134] 0 *** | 1.184 [1.166, 1.202] 0 *** |
| (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD seurat) / (Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD scvi_rf) | 0.790 [0.775, 0.805] 0 *** | 0.790 [0.775, 0.805] 0 *** | 0.789 [0.774, 0.804] 0 *** | 0.799 [0.786, 0.812] 0 *** |
| Dissection Angular gyrus AnG scvi_rf / Dissection Angular gyrus AnG scvi_knn | 1.259 [1.236, 1.281] 0 *** | 1.259 [1.236, 1.281] 0 *** | 1.259 [1.237, 1.282] 0 *** | 1.302 [1.282, 1.321] 0 *** |
| Dissection Angular gyrus AnG seurat / Dissection Angular gyrus AnG scvi_knn | 1.093 [1.074, 1.113] 2.4e-13 *** | 1.093 [1.074, 1.113] 2.4e-13 *** | 1.093 [1.074, 1.113] 2.4e-13 *** | 1.158 [1.141, 1.176] 0 *** |
| Dissection Angular gyrus AnG seurat / Dissection Angular gyrus AnG scvi_rf | 0.869 [0.853, 0.885] 0 *** | 0.869 [0.853, 0.885] 0 *** | 0.868 [0.852, 0.885] 0 *** | 0.890 [0.876, 0.904] 0 *** |
| Dissection Anterior cingulate cortex ACC scvi_rf / Dissection Anterior cingulate cortex ACC scvi_knn | 1.443 [1.418, 1.468] 0 *** | 1.443 [1.418, 1.468] 0 *** | 1.444 [1.419, 1.469] 0 *** | 1.476 [1.454, 1.497] 0 *** |
| Dissection Anterior cingulate cortex ACC seurat / Dissection Anterior cingulate cortex ACC scvi_knn | 1.299 [1.277, 1.323] 0 *** | 1.299 [1.277, 1.323] 0 *** | 1.298 [1.276, 1.321] 0 *** | 1.379 [1.358, 1.399] 0 *** |
| Dissection Anterior cingulate cortex ACC seurat / Dissection Anterior cingulate cortex ACC scvi_rf | 0.901 [0.884, 0.918] 1.5e-13 *** | 0.901 [0.884, 0.918] 1.5e-13 *** | 0.899 [0.883, 0.916] 5.9e-14 *** | 0.934 [0.920, 0.949] 2.9e-13 *** |
| Dissection Dorsolateral prefrontal cortex DFC scvi_rf / Dissection Dorsolateral prefrontal cortex DFC scvi_knn | 1.442 [1.419, 1.465] 0 *** | 1.442 [1.419, 1.465] 0 *** | 1.449 [1.426, 1.472] 0 *** | 1.443 [1.424, 1.462] 0 *** |
| Dissection Dorsolateral prefrontal cortex DFC seurat / Dissection Dorsolateral prefrontal cortex DFC scvi_knn | 1.101 [1.084, 1.119] 0 *** | 1.101 [1.084, 1.119] 0 *** | 1.104 [1.086, 1.121] 0 *** | 1.144 [1.129, 1.159] 0 *** |
| Dissection Dorsolateral prefrontal cortex DFC seurat / Dissection Dorsolateral prefrontal cortex DFC scvi_rf | 0.764 [0.751, 0.776] 0 *** | 0.764 [0.751, 0.776] 0 *** | 0.762 [0.749, 0.774] 0 *** | 0.793 [0.782, 0.804] 0 *** |
| Dissection Primary auditory cortexA1 scvi_rf / Dissection Primary auditory cortexA1 scvi_knn | 1.210 [1.188, 1.232] 0 *** | 1.210 [1.188, 1.232] 0 *** | 1.210 [1.189, 1.232] 0 *** | 1.248 [1.230, 1.267] 0 *** |
| Dissection Primary auditory cortexA1 seurat / Dissection Primary auditory cortexA1 scvi_knn **(star change)** | 1.038 [1.020, 1.057] 0.017 * | 1.038 [1.020, 1.057] 0.017 * | 1.038 [1.020, 1.057] 0.017 * | 1.106 [1.090, 1.123] 0 *** |
| Dissection Primary auditory cortexA1 seurat / Dissection Primary auditory cortexA1 scvi_rf | 0.858 [0.842, 0.874] 0 *** | 0.858 [0.842, 0.874] 0 *** | 0.858 [0.842, 0.874] 0 *** | 0.887 [0.873, 0.900] 0 *** |
| Dissection Primary somatosensory cortex S1 scvi_rf / Dissection Primary somatosensory cortex S1 scvi_knn | 1.278 [1.255, 1.301] 0 *** | 1.278 [1.255, 1.301] 0 *** | 1.279 [1.256, 1.302] 0 *** | 1.318 [1.298, 1.338] 0 *** |
| Dissection Primary somatosensory cortex S1 seurat / Dissection Primary somatosensory cortex S1 scvi_knn | 1.087 [1.068, 1.107] 4e-13 *** | 1.087 [1.068, 1.107] 4e-13 *** | 1.087 [1.068, 1.107] 4e-13 *** | 1.150 [1.133, 1.168] 0 *** |
| Dissection Primary somatosensory cortex S1 seurat / Dissection Primary somatosensory cortex S1 scvi_rf | 0.851 [0.835, 0.867] 0 *** | 0.851 [0.835, 0.867] 0 *** | 0.850 [0.835, 0.866] 0 *** | 0.873 [0.859, 0.887] 0 *** |
| Dissection Primary visual cortexV1 scvi_rf / Dissection Primary visual cortexV1 scvi_knn | 1.347 [1.324, 1.371] 0 *** | 1.347 [1.324, 1.371] 0 *** | 1.348 [1.325, 1.372] 0 *** | 1.362 [1.342, 1.382] 0 *** |
| Dissection Primary visual cortexV1 seurat / Dissection Primary visual cortexV1 scvi_knn | 1.332 [1.308, 1.356] 0 *** | 1.332 [1.308, 1.356] 0 *** | 1.332 [1.309, 1.356] 0 *** | 1.391 [1.371, 1.412] 0 *** |
| Dissection Primary visual cortexV1 seurat / Dissection Primary visual cortexV1 scvi_rf | 0.988 [0.970, 1.007] 1 ns | 0.988 [0.970, 1.007] 1 ns | 0.988 [0.970, 1.006] 1 ns | 1.022 [1.006, 1.037] 0.65 ns |
| whole cortex scvi_rf / whole cortex scvi_knn | 1.530 [1.504, 1.557] 0 *** | 1.530 [1.504, 1.557] 0 *** | 1.531 [1.505, 1.557] 0 *** | 1.581 [1.558, 1.603] 0 *** |
| whole cortex seurat / whole cortex scvi_knn | 0.796 [0.783, 0.809] 0 *** | 0.796 [0.783, 0.809] 0 *** | 0.796 [0.783, 0.809] 0 *** | 0.816 [0.805, 0.827] 0 *** |
| whole cortex seurat / whole cortex scvi_rf | 0.520 [0.511, 0.529] 0 *** | 0.520 [0.511, 0.529] 0 *** | 0.520 [0.511, 0.529] 0 *** | 0.516 [0.509, 0.523] 0 *** |

## mouse: fixed effects

| term | published est [95% CI] p | M0 est [95% CI] p | M1 est [95% CI] p |
|---|---|---|---|
| (Intercept) | 2.095 [1.150, 3.041] 1.4e-05 *** | 2.095 [1.150, 3.041] 1.4e-05 *** | 2.216 [1.120, 3.312] 7.4e-05 *** |
| cutoff0.05 | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.053, 0.053] 1 ns |
| cutoff0.1 | -0.000 [-0.060, 0.060] 1 ns | -0.000 [-0.060, 0.060] 1 ns | -0.000 [-0.053, 0.053] 1 ns |
| cutoff0.15 | -0.000 [-0.060, 0.060] 1 ns | -0.000 [-0.060, 0.060] 1 ns | -0.000 [-0.053, 0.053] 1 ns |
| cutoff0.2 | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.053, 0.053] 1 ns |
| cutoff0.25 | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.060, 0.060] 1 ns | 0.000 [-0.053, 0.053] 1 ns |
| cutoff0.5 | -0.110 [-0.169, -0.051] 0.00026 *** | -0.110 [-0.169, -0.051] 0.00026 *** | -0.111 [-0.163, -0.059] 2.7e-05 *** |
| cutoff0.75 | -0.583 [-0.639, -0.527] 7.9e-92 *** | -0.583 [-0.639, -0.527] 7.9e-92 *** | -0.594 [-0.643, -0.544] 6.3e-122 *** |
| methodscvi_knn | -0.401 [-0.468, -0.335] 3.1e-32 *** | -0.401 [-0.468, -0.335] 3.1e-32 *** | -0.406 [-0.465, -0.348] 3.2e-42 *** |
| methodscvi_knn:cutoff0.05 | -0.000 [-0.082, 0.082] 1 ns | -0.000 [-0.082, 0.082] 1 ns | -0.000 [-0.072, 0.072] 1 ns |
| methodscvi_knn:cutoff0.1 | 0.000 [-0.082, 0.082] 1 ns | 0.000 [-0.082, 0.082] 1 ns | 0.000 [-0.072, 0.072] 1 ns |
| methodscvi_knn:cutoff0.15 | -0.000 [-0.082, 0.082] 1 ns | -0.000 [-0.082, 0.082] 1 ns | 0.000 [-0.072, 0.072] 1 ns |
| methodscvi_knn:cutoff0.2 | -0.001 [-0.083, 0.081] 0.98 ns | -0.001 [-0.083, 0.081] 0.98 ns | -0.001 [-0.073, 0.071] 0.98 ns |
| methodscvi_knn:cutoff0.25 | -0.003 [-0.086, 0.079] 0.94 ns | -0.003 [-0.086, 0.079] 0.94 ns | -0.003 [-0.076, 0.069] 0.93 ns |
| methodscvi_knn:cutoff0.5 **(star change)** | -0.099 [-0.180, -0.018] 0.016 * | -0.099 [-0.180, -0.018] 0.016 * | -0.099 [-0.170, -0.028] 0.0065 ** |
| methodscvi_knn:cutoff0.75 **(star change)** | -0.071 [-0.148, 0.007] 0.075 ns | -0.071 [-0.148, 0.007] 0.075 ns | -0.069 [-0.137, -0.000] 0.049 * |
| methodscvi_rf | -0.512 [-0.578, -0.446] 4.6e-52 *** | -0.512 [-0.578, -0.446] 4.6e-52 *** | -0.525 [-0.584, -0.467] 1.9e-70 *** |
| methodscvi_rf:cutoff0.05 | -0.000 [-0.081, 0.081] 1 ns | -0.000 [-0.081, 0.081] 1 ns | -0.000 [-0.071, 0.071] 1 ns |
| methodscvi_rf:cutoff0.1 | 0.000 [-0.081, 0.081] 1 ns | 0.000 [-0.081, 0.081] 1 ns | 0.000 [-0.071, 0.071] 1 ns |
| methodscvi_rf:cutoff0.15 | -0.014 [-0.095, 0.067] 0.73 ns | -0.014 [-0.095, 0.067] 0.73 ns | -0.015 [-0.086, 0.056] 0.68 ns |
| methodscvi_rf:cutoff0.2 **(star change)** | -0.126 [-0.207, -0.045] 0.0022 ** | -0.126 [-0.207, -0.045] 0.0022 ** | -0.127 [-0.197, -0.056] 0.00046 *** |
| methodscvi_rf:cutoff0.25 | -0.313 [-0.393, -0.233] 1.9e-14 *** | -0.313 [-0.393, -0.233] 1.9e-14 *** | -0.315 [-0.385, -0.245] 1.7e-18 *** |
| methodscvi_rf:cutoff0.5 | -1.343 [-1.421, -1.264] 2.1e-246 *** | -1.343 [-1.421, -1.264] 2.1e-246 *** | -1.370 [-1.439, -1.301] 0 *** |
| methodscvi_rf:cutoff0.75 | -2.206 [-2.286, -2.125] 0 *** | -2.206 [-2.286, -2.125] 0 *** | -2.268 [-2.340, -2.197] 0 *** |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions 10x | 0.846 [0.801, 0.890] 4.5e-302 *** | 0.846 [0.801, 0.890] 4.5e-302 *** | 0.895 [0.855, 0.935] 0 *** |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions 10x:methodscvi_knn **(star change)** | -0.084 [-0.144, -0.024] 0.0059 ** | -0.084 [-0.144, -0.024] 0.0059 ** | -0.114 [-0.167, -0.061] 2.7e-05 *** |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions 10x:methodscvi_rf | 0.024 [-0.036, 0.083] 0.43 ns | 0.024 [-0.036, 0.083] 0.43 ns | -0.001 [-0.054, 0.052] 0.97 ns |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 **(star change)** | 0.041 [0.002, 0.081] 0.041 * | 0.041 [0.002, 0.081] 0.041 * | 0.024 [-0.011, 0.059] 0.18 ns |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4:methodscvi_knn | 0.439 [0.384, 0.494] 7.3e-55 *** | 0.439 [0.384, 0.494] 7.3e-55 *** | 0.461 [0.413, 0.509] 4.5e-78 *** |
| referenceSingle-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4:methodscvi_rf | 0.238 [0.184, 0.293] 8.8e-18 *** | 0.238 [0.184, 0.293] 8.8e-18 *** | 0.259 [0.211, 0.306] 1.7e-26 *** |
| referencewhole cortex | -0.080 [-0.120, -0.041] 6.5e-05 *** | -0.080 [-0.120, -0.041] 6.5e-05 *** | -0.067 [-0.102, -0.033] 0.00015 *** |
| referencewhole cortex:methodscvi_knn | 0.336 [0.281, 0.390] 1.5e-33 *** | 0.336 [0.281, 0.390] 1.5e-33 *** | 0.314 [0.267, 0.362] 4.7e-38 *** |
| referencewhole cortex:methodscvi_rf | 0.362 [0.307, 0.417] 2.4e-38 *** | 0.362 [0.307, 0.417] 2.4e-38 *** | 0.347 [0.299, 0.395] 2.4e-45 *** |
| subsample_ref100 | -0.018 [-0.038, 0.002] 0.082 ns | -0.018 [-0.038, 0.002] 0.082 ns | -0.015 [-0.032, 0.003] 0.1 ns |
| subsample_ref50 | -0.076 [-0.095, -0.056] 7.6e-14 *** | -0.076 [-0.095, -0.056] 7.6e-14 *** | -0.077 [-0.094, -0.059] 6.7e-18 *** |
| treatment_statetreatment **(star change)** | -0.051 [-0.075, -0.027] 3.1e-05 *** | -0.051 [-0.075, -0.027] 3.1e-05 *** | -0.070 [-0.419, 0.279] 0.69 ns |

## mouse: Figure 2D/2E contrasts

| term | published est [95% CI] p | M0 est [95% CI] p | M1 est [95% CI] p |
|---|---|---|---|
| subsample_ref100 / subsample_ref50 | 1.060 [1.039, 1.081] 2e-08 *** | 1.060 [1.039, 1.081] 2e-08 *** | 1.064 [1.046, 1.082] 4.7e-12 *** |
| subsample_ref500 / subsample_ref100 | 1.018 [0.998, 1.038] 0.19 ns | 1.018 [0.998, 1.038] 0.19 ns | 1.015 [0.997, 1.033] 0.24 ns |
| subsample_ref500 / subsample_ref50 | 1.079 [1.057, 1.100] 2.5e-13 *** | 1.079 [1.057, 1.100] 2.5e-13 *** | 1.080 [1.061, 1.098] 2.6e-14 *** |
| no treatment / treatment **(star change)** | 1.052 [1.027, 1.078] 3.1e-05 *** | 1.052 [1.027, 1.078] 3.1e-05 *** | 1.072 [0.756, 1.521] 0.69 ns |
| (Single-cell RNA-seq for all cortical  hippocampal regions 10x scvi_rf) / (Single-cell RNA-seq for all cortical  hippocampal regions 10x scvi_knn) | 0.997 [0.932, 1.066] 1 ns | 0.997 [0.932, 1.066] 1 ns | 0.994 [0.937, 1.054] 1 ns |
| (Single-cell RNA-seq for all cortical  hippocampal regions 10x seurat) / (Single-cell RNA-seq for all cortical  hippocampal regions 10x scvi_knn) | 1.625 [1.512, 1.745] 0 *** | 1.625 [1.512, 1.745] 0 *** | 1.682 [1.579, 1.793] 0 *** |
| (Single-cell RNA-seq for all cortical  hippocampal regions 10x seurat) / (Single-cell RNA-seq for all cortical  hippocampal regions 10x scvi_rf) | 1.630 [1.519, 1.749] 0 *** | 1.630 [1.519, 1.749] 0 *** | 1.693 [1.590, 1.802] 0 *** |
| (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 scvi_rf) / (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 scvi_knn) | 0.732 [0.687, 0.781] 1e-13 *** | 0.732 [0.687, 0.781] 1e-13 *** | 0.725 [0.685, 0.767] 3.7e-14 *** |
| (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 seurat) / (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 scvi_knn) | 0.963 [0.900, 1.031] 1 ns | 0.963 [0.900, 1.031] 1 ns | 0.947 [0.892, 1.005] 0.81 ns |
| (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 seurat) / (Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4 scvi_rf) | 1.315 [1.231, 1.405] 1.7e-13 *** | 1.315 [1.231, 1.405] 1.7e-13 *** | 1.306 [1.233, 1.384] 1.6e-13 *** |
| An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types scvi_rf / An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types scvi_knn **(star change)** | 0.895 [0.840, 0.954] 0.034 * | 0.895 [0.840, 0.954] 0.034 * | 0.888 [0.839, 0.939] 0.0018 ** |
| An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types seurat / An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types scvi_knn | 1.494 [1.398, 1.597] 0 *** | 1.494 [1.398, 1.597] 0 *** | 1.501 [1.416, 1.592] 0 *** |
| An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types seurat / An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types scvi_rf | 1.669 [1.562, 1.783] 0 *** | 1.669 [1.562, 1.783] 0 *** | 1.691 [1.596, 1.792] 0 *** |
| whole cortex scvi_rf / whole cortex scvi_knn | 0.919 [0.861, 0.980] 0.3 ns | 0.919 [0.861, 0.980] 0.3 ns | 0.917 [0.866, 0.970] 0.11 ns |
| whole cortex seurat / whole cortex scvi_knn | 1.068 [0.999, 1.142] 0.74 ns | 1.068 [0.999, 1.142] 0.74 ns | 1.096 [1.034, 1.163] 0.092 ns |
| whole cortex seurat / whole cortex scvi_rf | 1.162 [1.088, 1.242] 0.00052 *** | 1.162 [1.088, 1.242] 0.00052 *** | 1.196 [1.128, 1.267] 1.1e-07 *** |

