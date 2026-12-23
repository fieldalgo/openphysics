# Fixed

## English

- `galerkin.vibroacoustics3d`: **small parts solve, and answers near a resonance are checked.** The two coupling blocks differed by a factor ω², so the forced solve refused parts of about 30 µm and below, and some of 1 mm, as resonances, and the modes of a 1 µm part had displacements off by 4e-4 without an error. The system is now balanced, and the same problem from 1 nm to 1 km agrees within 1e-9. A lossless system that is nearly singular is solved a second time with a slightly moved frequency and matrix, and refused when the answer changes by more than 1e-3. Compared with a 50-digit solution, accepted answers around a resonance are right within 1.6e-7. **Changed:** displacements close to 0 Hz that were wrong (by 120 % for a 1.5 m rod at 1e-4 Hz) are refused, as is a free rod below 0.02 Hz. At ordinary sizes, forced responses change by at most 1.8e-10 and modes by 2.6e-9, which was the earlier error. [Validation](docs/packages/galerkin/vibroacoustics3d.md#validation).

## 한국어

- `galerkin.vibroacoustics3d`: **작은 부품이 풀리고, 공진 근처의 답을 확인합니다.** 두 결합 블록의 크기가 ω²배 달라서, 강제 응답 풀이는 약 30 µm 이하 부품 전부와 1 mm 부품 일부를 공진이라며 거부했고, 1 µm 부품의 모드는 오류 없이 변위가 4e-4 어긋났습니다. 이제 계의 균형을 맞추며, 같은 문제를 1 nm–1 km로 풀면 1e-9 안에서 같습니다. 손실 없는 계가 거의 특이하면 주파수와 행렬을 조금 움직여 한 번 더 풀고, 답이 1e-3 넘게 달라지면 거부합니다. 50자리 해와 비교하면 공진 근처에서 받아들인 답은 1.6e-7 안에서 맞습니다. **바뀜:** 0 Hz 가까이에서 틀리던 변위(1.5 m 막대의 1e-4 Hz에서 120 %)를 거부하며, 0.02 Hz보다 낮은 자유 막대도 거부합니다. 보통 크기에서 강제 응답은 최대 1.8e-10, 모드는 2.6e-9 바뀌는데, 후자는 이전 답의 오차입니다. [검증](packages/galerkin/vibroacoustics3d.md#검증).
