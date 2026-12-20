# Changed

## English

- `galerkin`: **the 3D Maxwell GMRES preconditioner takes three V-cycles on each auxiliary problem.** With one V-cycle on the nodal vector space and one on the vertex gradients, the iterations grew 1.77 times from m = 12 to 24 on the empty guide, against a registered 1.5. Three V-cycles (a fixed linear operator) give 163, 154 and 201.5 iterations at m = 6, 12 and 24, a growth of 1.31, now met. The agreement with the direct solve (≤ 5.2e-11 field, ≤ 1.4e-11 S) and the m = 24 size gate are met. The setting was chosen on probes of that same case (a selection effect). On the same guide at 1.2 f_c, reported and not judged, the growth is 1.32. It costs time at the sizes measured: 2.2 to 6.3 times as long on the m = 6 cases, and 929 s against 729 s at m = 24. The eddy-current solver keeps one V-cycle; the direct solve stays the default. [Iterative solver](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: **3D Maxwell GMRES 전처리가 보조 문제마다 V-cycle을 세 번 씁니다.** 절점 벡터 공간과 꼭짓점 기울기에 V-cycle을 한 번씩 쓰면 빈 도파관에서 m = 12 → 24 반복이 1.77배 늘었습니다(등록 1.5). 세 번(고정 선형 연산자)이면 m = 6, 12, 24에서 반복 163, 154, 201.5로 1.31배가 되어 이제 충족합니다. 직접 풀이와의 일치(장 ≤ 5.2e-11, S ≤ 1.4e-11)와 m = 24 크기 기준도 충족합니다. 설정은 같은 사례의 탐침으로 골랐습니다(선택 효과). 같은 도파관 1.2 f_c에서는(판정 아닌 보고) 1.32배입니다. 잰 크기에서는 시간이 더 듭니다. m = 6 사례는 2.2–6.3배, m = 24는 729 s 대신 929 s입니다. 와전류 풀이는 V-cycle 한 번을 그대로 쓰고, 기본값은 계속 직접 풀이입니다. [반복 풀이](packages/galerkin/maxwell3d.md#반복-풀이gmres).
