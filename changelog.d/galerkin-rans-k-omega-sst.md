# Added

## English

- `galerkin`: **2D steady RANS with Menter's k-omega SST model (experimental).** `galerkin.rans_sst.solve_rans_k_omega_sst_2d` solves incompressible RANS with the 1994 model (form SSTm) in k and g = ω^(−1/2), which is 0 on a wall, so no wall value of ω is needed. It shares the elements and the iteration of `galerkin.rans`; the results of the Spalart–Allmaras solver are unchanged. A fully developed channel agrees with a 1D reference within 0.02 %. On a turbulent flat plate at Re = 5e6 c_f is within 0.6 % of the published value on the finest mesh; the iteration needs a suitable start, and three registered criteria are not met. The two criteria of a backward-facing step are not met either: its finest mesh does not converge. Every call warns that the solver is experimental. See [2D RANS with the k-omega SST model](docs/packages/galerkin/rans_sst.md).

## 한국어

- `galerkin`: **Menter k-ω SST 모델의 2D 정상 RANS(실험적).** `galerkin.rans_sst.solve_rans_k_omega_sst_2d`가 1994년 모델(SSTm 형식)로 비압축성 RANS를 풉니다. 미지수는 k와 g = ω^(−1/2)입니다. g는 벽에서 0이라 ω의 벽값이 필요 없습니다. 요소와 반복은 `galerkin.rans`와 같은 것을 쓰며, Spalart–Allmaras 풀이의 결과는 바뀌지 않습니다. 완전 발달 채널은 1D 기준과 0.02 % 안에서 같습니다. Re = 5e6의 난류 평판에서 가장 고운 메시의 c_f가 공개값과 0.6 % 안에서 같습니다. 반복에는 알맞은 출발점이 필요하고, 등록한 기준 셋은 미충족입니다. 후향 계단의 기준 둘도 미충족입니다. 가장 고운 메시가 수렴하지 않습니다. 부를 때마다 실험적이라고 경고합니다. [k-ω SST 모델의 2D RANS](packages/galerkin/rans_sst.md) 참고.
