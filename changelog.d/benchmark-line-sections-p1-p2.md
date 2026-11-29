# Added

## English

- Benchmarks: **P1 against P2 on PCB line cross-sections.** `benchmarks/benchmark_line_sections.py` meshes a stripline, a thin and a 35 µm microstrip and a coupled pair with meshine. It measures Z0 and eps_eff error, unknowns and time for P1 and P2 on uniform and corner-graded meshes. Uniform meshes are limited to about first order in `h` by the edge singularity for both orders; graded P2 recovers order 4 and reaches 0.01 % in about 2 s, some 10 to 15 times sooner than graded P1. [Results](benchmarks/line_sections_p1_p2.md).

## 한국어

- 벤치마크: **PCB 선로 단면에서 P1 대 P2.** `benchmarks/benchmark_line_sections.py`가 meshine으로 스트립라인, 얇은 마이크로스트립과 35 µm 마이크로스트립, 결합 쌍을 메시합니다. 균일 메시와 모서리 등급 메시에서 P1과 P2의 Z0·eps_eff 오차, 미지수, 시간을 잽니다. 균일 메시는 모서리 특이성 때문에 두 차수 모두 `h`에 대해 약 1차로 제한되고, 등급을 준 P2는 4차를 회복해 약 2초에 0.01 %에 이릅니다. 이는 등급을 준 P1보다 10~15배쯤 빠릅니다. [결과](../../../../benchmarks/line_sections_p1_p2.md).
