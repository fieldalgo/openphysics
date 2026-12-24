# Added

## English

- `galerkin`: **The terms of Menter's k-ω SST turbulence model, without a solver.** `galerkin.rans_sst.sst_terms` evaluates the 1994 model (form SSTm) at points in k and g = ω^(−1/2), which is zero at a wall. It is checked to 1e-12 against the model typed separately in ω, and it does not depend on the units. No flow can be solved with it yet.

## 한국어

- `galerkin`: **Menter k-ω SST 난류 모델의 항(해석기는 아직 없음).** `galerkin.rans_sst.sst_terms`는 1994년 모델(SSTm 형식)을 k와 g = ω^(−1/2)로 점마다 계산합니다. g는 벽에서 0입니다. ω로 따로 적은 모델과 1e-12 안에서 같고, 결과가 단위에 따라 달라지지 않습니다. 아직 이것으로 유동을 풀 수는 없습니다.
