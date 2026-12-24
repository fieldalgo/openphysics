# Changed

## English

- `simcase` Studio: **a separated body moved rigidly by its supports now passes**, corrected to the exact rigid motion (no stress, no work). Its first solution's rounding has no work scale to be measured against, so its check fails, and the one correction of a failed check gives the exact motion. A rigid motion the correction does not make exact is still refused for its rounding. The test asserts the motion, the stress and the works themselves, and passes with the OpenBLAS kernels Haswell, Zen, SkylakeX and Prescott.

## 한국어

- `simcase` Studio: **지지가 강체로 옮기는 분리된 바디가 이제 통과합니다.** 정확한 강체 운동(응력과 일 없음)으로 보정되기 때문입니다. 첫 해의 반올림은 잴 일의 척도가 없어 검사에 실패하고, 실패한 검사의 한 번 보정이 정확한 운동을 줍니다. 보정으로도 정확해지지 않는 강체 운동은 여전히 반올림 때문에 거부됩니다. 시험은 운동, 응력, 일 자체를 확인하며, OpenBLAS 커널 Haswell, Zen, SkylakeX, Prescott에서 통과합니다.
