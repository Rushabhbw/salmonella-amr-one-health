# Machine-learning report

Generated: 2026-11-25 05:19  
Script: `workflow/scripts/08_train_evaluate_models.py`

## Method

- Models, features and hyperparameters are fixed in advance (see the script header). Nothing is tuned on test data. Threshold 0.5.
- Same isolates, same splits and the same labels as the rule-based baseline; every model is compared with the rules on exactly the same test isolates.
- MCC and sensitivity/specificity have cluster-bootstrap intervals (whole SNP-cluster groups resampled). 'Difference in MCC' is model minus rules, with a paired interval; 'better' or 'worse' means the interval excludes 0. AUC is pooled over test isolates and has no interval. Intervals here use 1000 resamples (2,000 in the baseline report), so the rules row can differ from the baseline report in the third decimal.
- `random5` is a deliberately leaky split (about 92% of test isolates have a close relative in training). It shows how much an unfair evaluation inflates results and is not used to judge any model.
- `rf_no_catalog` cannot see the elements NCBI links to the antibiotic. It shows what linkage between genes alone can predict.

## tetracycline

| Split | Model | Test R / S | Groups | Sensitivity | Specificity | MCC (95% CI) | Difference in MCC vs rules (95% CI) | Verdict | AUC |
|---|---|---|---|---|---|---|---|---|---|
| fold5 | rules (baseline) | 4718 / 4476 | 1113 | 0.986 | 0.993 | 0.978 (0.973 to 0.982) |  |  |  |
| fold5 | lr | 4718 / 4476 | 1113 | 0.985 | 0.993 | 0.978 (0.973 to 0.982) | -0.000 (-0.002 to 0.001) | no clear difference | 0.990 |
| fold5 | rf | 4718 / 4476 | 1113 | 0.986 | 0.989 | 0.975 (0.969 to 0.979) | -0.004 (-0.007 to -0.001) | worse than rules | 0.991 |
| fold5 | hgb | 4718 / 4476 | 1113 | 0.984 | 0.986 | 0.970 (0.959 to 0.977) | -0.009 (-0.019 to -0.001) | worse than rules | 0.986 |
| fold5 | hgb_partial | 4718 / 4476 | 1113 | 0.984 | 0.985 | 0.969 (0.959 to 0.977) | -0.009 (-0.020 to -0.002) | worse than rules | 0.986 |
| fold5 | rf_no_catalog | 4718 / 4476 | 1113 | 0.812 | 0.847 | 0.659 (0.523 to 0.768) | -0.320 (-0.453 to -0.208) | worse than rules | 0.835 |
| fold5 | lr_rules † | 4718 / 4476 | 1113 | 0.986 | 0.993 | 0.978 (0.973 to 0.982) | 0.000 (0.000 to 0.000) | no clear difference | 0.990 |
| fold5 | hgb_rules † | 4718 / 4476 | 1113 | 0.986 | 0.989 | 0.975 (0.970 to 0.979) | -0.003 (-0.006 to -0.000) | worse than rules | 0.990 |
| transfer_disjoint | rules (baseline) | 145 / 113 | 137 | 0.993 | 0.982 | 0.976 (0.943 to 1.000) |  |  |  |
| transfer_disjoint | lr | 145 / 113 | 137 | 0.986 | 0.991 | 0.976 (0.940 to 1.000) | 0.000 (-0.024 to 0.021) | no clear difference | 0.991 |
| transfer_disjoint | rf | 145 / 113 | 137 | 0.993 | 0.938 | 0.938 (0.876 to 0.984) | -0.039 (-0.101 to 0.008) | no clear difference | 0.994 |
| transfer_disjoint | hgb | 145 / 113 | 137 | 0.986 | 0.938 | 0.930 (0.866 to 0.976) | -0.047 (-0.114 to 0.000) | no clear difference | 0.991 |
| transfer_disjoint | hgb_partial | 145 / 113 | 137 | 0.986 | 0.938 | 0.930 (0.866 to 0.976) | -0.047 (-0.114 to 0.000) | no clear difference | 0.990 |
| transfer_disjoint | rf_no_catalog | 145 / 113 | 137 | 0.834 | 0.761 | 0.597 (0.466 to 0.705) | -0.379 (-0.508 to -0.267) | worse than rules | 0.866 |
| transfer_disjoint | lr_rules † | 145 / 113 | 137 | 0.993 | 0.982 | 0.976 (0.943 to 1.000) | 0.000 (0.000 to 0.000) | no clear difference | 0.992 |
| transfer_disjoint | hgb_rules † | 145 / 113 | 137 | 0.993 | 0.956 | 0.953 (0.899 to 0.993) | -0.023 (-0.071 to 0.000) | no clear difference | 0.996 |
| time | rules (baseline) | 1863 / 1842 | 377 | 0.989 | 0.997 | 0.987 (0.981 to 0.991) |  |  |  |
| time | lr | 1863 / 1842 | 377 | 0.989 | 0.997 | 0.987 (0.981 to 0.991) | 0.000 (0.000 to 0.000) | no clear difference | 0.995 |
| time | rf | 1863 / 1842 | 377 | 0.990 | 0.995 | 0.985 (0.979 to 0.991) | -0.002 (-0.005 to 0.002) | no clear difference | 0.995 |
| time | hgb | 1863 / 1842 | 377 | 0.991 | 0.985 | 0.976 (0.956 to 0.991) | -0.011 (-0.029 to 0.002) | no clear difference | 0.993 |
| time | hgb_partial | 1863 / 1842 | 377 | 0.991 | 0.985 | 0.976 (0.956 to 0.991) | -0.011 (-0.029 to 0.002) | no clear difference | 0.990 |
| time | rf_no_catalog | 1863 / 1842 | 377 | 0.936 | 0.756 | 0.704 (0.552 to 0.831) | -0.283 (-0.432 to -0.156) | worse than rules | 0.903 |
| time | lr_rules † | 1863 / 1842 | 377 | 0.989 | 0.997 | 0.987 (0.981 to 0.991) | 0.000 (0.000 to 0.000) | no clear difference | 0.995 |
| time | hgb_rules † | 1863 / 1842 | 377 | 0.989 | 0.997 | 0.987 (0.981 to 0.991) | 0.000 (0.000 to 0.000) | no clear difference | 0.993 |
| random5 | rules (baseline) | 4718 / 4476 | 1113 | 0.986 | 0.993 | 0.978 (0.973 to 0.982) |  |  |  |
| random5 | lr | 4718 / 4476 | 1113 | 0.985 | 0.993 | 0.978 (0.973 to 0.982) | -0.000 (-0.001 to 0.000) | no clear difference | 0.990 |
| random5 | rf | 4718 / 4476 | 1113 | 0.986 | 0.991 | 0.977 (0.971 to 0.980) | -0.002 (-0.004 to -0.000) | worse than rules | 0.991 |
| random5 | hgb | 4718 / 4476 | 1113 | 0.985 | 0.991 | 0.977 (0.971 to 0.981) | -0.002 (-0.004 to -0.000) | worse than rules | 0.990 |
| random5 | hgb_partial | 4718 / 4476 | 1113 | 0.985 | 0.991 | 0.976 (0.970 to 0.980) | -0.003 (-0.005 to -0.001) | worse than rules | 0.990 |
| random5 | rf_no_catalog | 4718 / 4476 | 1113 | 0.827 | 0.894 | 0.722 (0.579 to 0.816) | -0.257 (-0.400 to -0.160) | worse than rules | 0.906 |
| random5 | lr_rules † | 4718 / 4476 | 1113 | 0.986 | 0.993 | 0.978 (0.973 to 0.982) | 0.000 (0.000 to 0.000) | no clear difference | 0.990 |
| random5 | hgb_rules † | 4718 / 4476 | 1113 | 0.986 | 0.992 | 0.978 (0.972 to 0.982) | -0.001 (-0.002 to 0.000) | no clear difference | 0.991 |

## ampicillin

| Split | Model | Test R / S | Groups | Sensitivity | Specificity | MCC (95% CI) | Difference in MCC vs rules (95% CI) | Verdict | AUC |
|---|---|---|---|---|---|---|---|---|---|
| fold5 | rules (baseline) | 2363 / 6879 | 1121 | 0.970 | 0.995 | 0.971 (0.960 to 0.977) |  |  |  |
| fold5 | lr | 2363 / 6879 | 1121 | 0.924 | 0.994 | 0.938 (0.894 to 0.966) | -0.033 (-0.080 to -0.004) | worse than rules | 0.981 |
| fold5 | rf | 2363 / 6879 | 1121 | 0.941 | 0.995 | 0.951 (0.939 to 0.962) | -0.020 (-0.031 to -0.007) | worse than rules | 0.982 |
| fold5 | hgb | 2363 / 6879 | 1121 | 0.906 | 0.978 | 0.892 (0.785 to 0.962) | -0.079 (-0.190 to -0.007) | worse than rules | 0.968 |
| fold5 | hgb_partial | 2363 / 6879 | 1121 | 0.872 | 0.983 | 0.879 (0.738 to 0.966) | -0.092 (-0.237 to -0.002) | worse than rules | 0.971 |
| fold5 | rf_no_catalog | 2363 / 6879 | 1121 | 0.433 | 0.895 | 0.365 (0.273 to 0.483) | -0.605 (-0.700 to -0.482) | worse than rules | 0.689 |
| fold5 | lr_rules † | 2363 / 6879 | 1121 | 0.970 | 0.995 | 0.971 (0.960 to 0.977) | 0.000 (0.000 to 0.000) | no clear difference | 0.982 |
| fold5 | hgb_rules † | 2363 / 6879 | 1121 | 0.959 | 0.995 | 0.963 (0.948 to 0.974) | -0.008 (-0.020 to -0.000) | worse than rules | 0.982 |
| transfer_disjoint | rules (baseline) | 129 / 141 | 143 | 0.992 | 1.000 | 0.993 (0.973 to 1.000) |  |  |  |
| transfer_disjoint | lr | 129 / 141 | 143 | 0.938 | 1.000 | 0.942 (0.888 to 0.981) | -0.050 (-0.100 to -0.013) | worse than rules | 0.990 |
| transfer_disjoint | rf | 129 / 141 | 143 | 0.953 | 1.000 | 0.956 (0.913 to 0.986) | -0.036 (-0.076 to -0.007) | worse than rules | 0.995 |
| transfer_disjoint | hgb | 129 / 141 | 143 | 0.938 | 0.986 | 0.927 (0.867 to 0.971) | -0.066 (-0.126 to -0.024) | worse than rules | 0.980 |
| transfer_disjoint | hgb_partial | 129 / 141 | 143 | 0.946 | 0.986 | 0.934 (0.876 to 0.977) | -0.059 (-0.117 to -0.018) | worse than rules | 0.982 |
| transfer_disjoint | rf_no_catalog | 129 / 141 | 143 | 0.690 | 0.901 | 0.607 (0.428 to 0.753) | -0.385 (-0.560 to -0.241) | worse than rules | 0.852 |
| transfer_disjoint | lr_rules † | 129 / 141 | 143 | 0.992 | 1.000 | 0.993 (0.973 to 1.000) | 0.000 (0.000 to 0.000) | no clear difference | 0.997 |
| transfer_disjoint | hgb_rules † | 129 / 141 | 143 | 0.984 | 1.000 | 0.985 (0.958 to 1.000) | -0.007 (-0.026 to 0.000) | no clear difference | 0.992 |
| time | rules (baseline) | 714 / 3001 | 380 | 0.985 | 0.997 | 0.982 (0.951 to 0.989) |  |  |  |
| time | lr | 714 / 3001 | 380 | 0.899 | 0.985 | 0.897 (0.824 to 0.975) | -0.084 (-0.161 to -0.003) | worse than rules | 0.987 |
| time | rf | 714 / 3001 | 380 | 0.924 | 0.996 | 0.943 (0.913 to 0.976) | -0.039 (-0.072 to -0.004) | worse than rules | 0.989 |
| time | hgb | 714 / 3001 | 380 | 0.941 | 0.897 | 0.749 (0.575 to 0.970) | -0.233 (-0.414 to -0.010) | worse than rules | 0.960 |
| time | hgb_partial | 714 / 3001 | 380 | 0.936 | 0.898 | 0.746 (0.568 to 0.970) | -0.236 (-0.421 to -0.010) | worse than rules | 0.964 |
| time | rf_no_catalog | 714 / 3001 | 380 | 0.577 | 0.819 | 0.357 (0.140 to 0.527) | -0.625 (-0.838 to -0.452) | worse than rules | 0.720 |
| time | lr_rules † | 714 / 3001 | 380 | 0.985 | 0.997 | 0.982 (0.951 to 0.989) | 0.000 (0.000 to 0.000) | no clear difference | 0.991 |
| time | hgb_rules † | 714 / 3001 | 380 | 0.985 | 0.997 | 0.982 (0.951 to 0.989) | 0.000 (0.000 to 0.000) | no clear difference | 0.990 |
| random5 | rules (baseline) | 2363 / 6879 | 1121 | 0.970 | 0.995 | 0.971 (0.960 to 0.977) |  |  |  |
| random5 | lr | 2363 / 6879 | 1121 | 0.963 | 0.996 | 0.967 (0.955 to 0.975) | -0.003 (-0.007 to -0.001) | worse than rules | 0.985 |
| random5 | rf | 2363 / 6879 | 1121 | 0.964 | 0.995 | 0.967 (0.954 to 0.975) | -0.004 (-0.007 to -0.001) | worse than rules | 0.984 |
| random5 | hgb | 2363 / 6879 | 1121 | 0.963 | 0.996 | 0.967 (0.954 to 0.974) | -0.004 (-0.007 to -0.001) | worse than rules | 0.980 |
| random5 | hgb_partial | 2363 / 6879 | 1121 | 0.967 | 0.995 | 0.969 (0.957 to 0.977) | -0.001 (-0.007 to 0.003) | no clear difference | 0.983 |
| random5 | rf_no_catalog | 2363 / 6879 | 1121 | 0.441 | 0.951 | 0.479 (0.385 to 0.580) | -0.492 (-0.587 to -0.392) | worse than rules | 0.812 |
| random5 | lr_rules † | 2363 / 6879 | 1121 | 0.970 | 0.995 | 0.971 (0.960 to 0.977) | 0.000 (0.000 to 0.000) | no clear difference | 0.985 |
| random5 | hgb_rules † | 2363 / 6879 | 1121 | 0.969 | 0.995 | 0.970 (0.958 to 0.977) | -0.001 (-0.003 to 0.000) | no clear difference | 0.983 |

## ceftriaxone

| Split | Model | Test R / S | Groups | Sensitivity | Specificity | MCC (95% CI) | Difference in MCC vs rules (95% CI) | Verdict | AUC |
|---|---|---|---|---|---|---|---|---|---|
| fold5 | rules (baseline) | 1177 / 7974 | 1094 | 0.960 | 0.999 | 0.972 (0.953 to 0.982) |  |  |  |
| fold5 | lr | 1177 / 7974 | 1094 | 0.879 | 0.999 | 0.925 (0.882 to 0.964) | -0.047 (-0.096 to -0.005) | worse than rules | 0.981 |
| fold5 | rf | 1177 / 7974 | 1094 | 0.925 | 0.999 | 0.951 (0.934 to 0.963) | -0.021 (-0.035 to -0.007) | worse than rules | 0.983 |
| fold5 | hgb | 1177 / 7974 | 1094 | 0.773 | 0.988 | 0.816 (0.629 to 0.958) | -0.156 (-0.349 to -0.010) | worse than rules | 0.947 |
| fold5 | hgb_partial | 1177 / 7974 | 1094 | 0.778 | 0.991 | 0.829 (0.654 to 0.963) | -0.143 (-0.324 to -0.005) | worse than rules | 0.954 |
| fold5 | rf_no_catalog | 1177 / 7974 | 1094 | 0.284 | 0.955 | 0.302 (0.198 to 0.400) | -0.670 (-0.768 to -0.567) | worse than rules | 0.799 |
| fold5 | lr_rules † | 1177 / 7974 | 1094 | 0.960 | 0.999 | 0.972 (0.953 to 0.982) | 0.000 (0.000 to 0.000) | no clear difference | 0.981 |
| fold5 | hgb_rules † | 1177 / 7974 | 1094 | 0.958 | 0.998 | 0.969 (0.947 to 0.980) | -0.003 (-0.009 to 0.000) | no clear difference | 0.979 |
| transfer_disjoint | rules (baseline) | 45 / 224 | 142 | 0.978 | 1.000 | 0.987 (0.949 to 1.000) |  |  |  |
| transfer_disjoint | lr | 45 / 224 | 142 | 0.800 | 1.000 | 0.877 (0.733 to 0.967) | -0.110 (-0.257 to -0.020) | worse than rules | 0.973 |
| transfer_disjoint | rf | 45 / 224 | 142 | 0.800 | 1.000 | 0.877 (0.733 to 0.967) | -0.110 (-0.257 to -0.020) | worse than rules | 0.985 |
| transfer_disjoint | hgb | 45 / 224 | 142 | 0.756 | 0.991 | 0.818 (0.664 to 0.925) | -0.168 (-0.318 to -0.062) | worse than rules | 0.905 |
| transfer_disjoint | hgb_partial | 45 / 224 | 142 | 0.778 | 0.996 | 0.848 (0.706 to 0.944) | -0.139 (-0.282 to -0.042) | worse than rules | 0.911 |
| transfer_disjoint | rf_no_catalog | 45 / 224 | 142 | 0.467 | 0.951 | 0.481 (0.144 to 0.718) | -0.505 (-0.840 to -0.273) | worse than rules | 0.839 |
| transfer_disjoint | lr_rules † | 45 / 224 | 142 | 0.956 | 1.000 | 0.973 (0.926 to 1.000) | -0.013 (-0.048 to 0.000) | no clear difference | 0.998 |
| transfer_disjoint | hgb_rules † | 45 / 224 | 142 | 0.911 | 1.000 | 0.946 (0.869 to 0.989) | -0.041 (-0.105 to 0.000) | no clear difference | 0.982 |
| time | rules (baseline) | 402 / 3276 | 367 | 0.975 | 0.999 | 0.982 (0.926 to 0.992) |  |  |  |
| time | lr | 402 / 3276 | 367 | 0.761 | 0.999 | 0.855 (0.828 to 0.938) | -0.127 (-0.160 to -0.024) | worse than rules | 0.982 |
| time | rf | 402 / 3276 | 367 | 0.858 | 0.998 | 0.909 (0.847 to 0.935) | -0.072 (-0.093 to -0.029) | worse than rules | 0.987 |
| time | hgb | 402 / 3276 | 367 | 0.756 | 0.944 | 0.645 (0.544 to 0.907) | -0.337 (-0.445 to -0.054) | worse than rules | 0.925 |
| time | hgb_partial | 402 / 3276 | 367 | 0.754 | 0.946 | 0.647 (0.544 to 0.911) | -0.335 (-0.447 to -0.048) | worse than rules | 0.932 |
| time | rf_no_catalog | 402 / 3276 | 367 | 0.649 | 0.892 | 0.452 (0.162 to 0.529) | -0.530 (-0.785 to -0.453) | worse than rules | 0.870 |
| time | lr_rules † | 402 / 3276 | 367 | 0.973 | 0.999 | 0.980 (0.919 to 0.991) | -0.001 (-0.013 to 0.000) | no clear difference | 0.988 |
| time | hgb_rules † | 402 / 3276 | 367 | 0.975 | 0.999 | 0.982 (0.926 to 0.992) | 0.000 (0.000 to 0.000) | no clear difference | 0.988 |
| random5 | rules (baseline) | 1177 / 7974 | 1094 | 0.960 | 0.999 | 0.972 (0.953 to 0.982) |  |  |  |
| random5 | lr | 1177 / 7974 | 1094 | 0.952 | 0.999 | 0.968 (0.945 to 0.979) | -0.004 (-0.011 to -0.001) | worse than rules | 0.983 |
| random5 | rf | 1177 / 7974 | 1094 | 0.952 | 0.999 | 0.968 (0.946 to 0.979) | -0.004 (-0.012 to -0.001) | worse than rules | 0.983 |
| random5 | hgb | 1177 / 7974 | 1094 | 0.946 | 0.998 | 0.963 (0.936 to 0.975) | -0.009 (-0.021 to -0.004) | worse than rules | 0.975 |
| random5 | hgb_partial | 1177 / 7974 | 1094 | 0.958 | 0.999 | 0.971 (0.950 to 0.981) | -0.001 (-0.009 to 0.005) | no clear difference | 0.981 |
| random5 | rf_no_catalog | 1177 / 7974 | 1094 | 0.411 | 0.974 | 0.486 (0.329 to 0.591) | -0.486 (-0.638 to -0.385) | worse than rules | 0.865 |
| random5 | lr_rules † | 1177 / 7974 | 1094 | 0.960 | 0.999 | 0.972 (0.953 to 0.982) | 0.000 (0.000 to 0.000) | no clear difference | 0.984 |
| random5 | hgb_rules † | 1177 / 7974 | 1094 | 0.958 | 0.999 | 0.970 (0.951 to 0.980) | -0.002 (-0.006 to 0.000) | no clear difference | 0.980 |

† Exploratory: added after the first results were seen, so it is not part of the design fixed in advance.

## How much does an unfair split inflate the result? (MCC, random5 minus fold5)

| Antibiotic | Model | MCC grouped (fair) | MCC random (leaky) | Inflation |
|---|---|---|---|---|
| tetracycline | lr | 0.978 | 0.978 | 0.000 |
| tetracycline | rf | 0.975 | 0.977 | 0.002 |
| tetracycline | hgb | 0.970 | 0.977 | 0.007 |
| tetracycline | hgb_partial | 0.969 | 0.976 | 0.007 |
| tetracycline | rf_no_catalog | 0.659 | 0.722 | 0.063 |
| tetracycline | lr_rules | 0.978 | 0.978 | 0.000 |
| tetracycline | hgb_rules | 0.975 | 0.978 | 0.002 |
| ampicillin | lr | 0.938 | 0.967 | 0.030 |
| ampicillin | rf | 0.951 | 0.967 | 0.016 |
| ampicillin | hgb | 0.892 | 0.967 | 0.075 |
| ampicillin | hgb_partial | 0.879 | 0.969 | 0.090 |
| ampicillin | rf_no_catalog | 0.365 | 0.479 | 0.113 |
| ampicillin | lr_rules | 0.971 | 0.971 | 0.000 |
| ampicillin | hgb_rules | 0.963 | 0.970 | 0.007 |
| ceftriaxone | lr | 0.925 | 0.968 | 0.043 |
| ceftriaxone | rf | 0.951 | 0.968 | 0.016 |
| ceftriaxone | hgb | 0.816 | 0.963 | 0.147 |
| ceftriaxone | hgb_partial | 0.829 | 0.971 | 0.141 |
| ceftriaxone | rf_no_catalog | 0.302 | 0.486 | 0.184 |
| ceftriaxone | lr_rules | 0.972 | 0.972 | 0.000 |
| ceftriaxone | hgb_rules | 0.969 | 0.970 | 0.001 |

## Shortcut test: what can co-occurring genes alone predict? (rf_no_catalog)

| Antibiotic | Split | Test R / S | Sensitivity | Specificity | MCC (95% CI) |
|---|---|---|---|---|---|
| tetracycline | fold5 | 4718 / 4476 | 0.812 | 0.847 | 0.659 (0.523 to 0.768) |
| tetracycline | transfer_disjoint | 145 / 113 | 0.834 | 0.761 | 0.597 (0.466 to 0.705) |
| tetracycline | time | 1863 / 1842 | 0.936 | 0.756 | 0.704 (0.552 to 0.831) |
| tetracycline | random5 | 4718 / 4476 | 0.827 | 0.894 | 0.722 (0.579 to 0.816) |
| ampicillin | fold5 | 2363 / 6879 | 0.433 | 0.895 | 0.365 (0.273 to 0.483) |
| ampicillin | transfer_disjoint | 129 / 141 | 0.690 | 0.901 | 0.607 (0.428 to 0.753) |
| ampicillin | time | 714 / 3001 | 0.577 | 0.819 | 0.357 (0.140 to 0.527) |
| ampicillin | random5 | 2363 / 6879 | 0.441 | 0.951 | 0.479 (0.385 to 0.580) |
| ceftriaxone | fold5 | 1177 / 7974 | 0.284 | 0.955 | 0.302 (0.198 to 0.400) |
| ceftriaxone | transfer_disjoint | 45 / 224 | 0.467 | 0.951 | 0.481 (0.144 to 0.718) |
| ceftriaxone | time | 402 / 3276 | 0.649 | 0.892 | 0.452 (0.162 to 0.529) |
| ceftriaxone | random5 | 1177 / 7974 | 0.411 | 0.974 | 0.486 (0.329 to 0.591) |

A high MCC here means the antibiotic's resistance can be guessed from other genes (linkage). Compare `random5` with `fold5`, `transfer_disjoint` and `time`: a gap means the shortcut works inside known lineages and does not transfer to new ones.

## What do the models rely on? (trained on all labelled primary isolates; for interpretation only)

| Antibiotic | Model | Weight on catalog-linked elements | Top 6 elements (* = not linked by the catalog) |
|---|---|---|---|
| tetracycline | lr | 55% | tet(B), tet(A), tet(C), tet(G), blaCARB-2*, floR* |
| tetracycline | rf | 63% | tet(B), tet(A), sul2*, aph(6)-Id*, aph(3'')-Ib*, tet(C) |
| ampicillin | lr | 63% | blaTEM-1, blaCMY-2, blaCTX-M-65, blaHER-3, blaCARB-2, blaCTX-M-1 |
| ampicillin | rf | 78% | blaTEM-1, blaCMY-2, blaCTX-M-65, sul2*, blaHER-3, tet(A)* |
| ceftriaxone | lr | 42% | blaCMY-2, blaCTX-M-65, blaCTX-M-1, blaCTX-M-15, fosA7.2*, sul2* |
| ceftriaxone | rf | 74% | blaCMY-2, blaCTX-M-65, sul2*, tet(A)*, floR*, aph(3')-Ia* |

Logistic regression weight is the absolute coefficient; random forest weight is impurity importance. Both are rough guides, and correlated genes share weight.

## How to read this

- The rule-based baseline is strong, so a model can only help where the rules miss resistance. 'No clear difference' is an honest result.
- Only `fold5`, `transfer_disjoint` and `time` count. `transfer_disjoint` tests only 270 human isolates, mostly from one 2014 study, so its intervals are wide.
- No hyperparameter search was done. If a model looks underfitted, tuning would need nested grouped cross-validation.
- Labels are submitter-supplied; models can learn label noise as easily as biology.
