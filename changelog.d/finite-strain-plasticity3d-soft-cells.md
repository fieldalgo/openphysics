# Fixed

## English

- `galerkin`, `simcase`: **large-strain plasticity says when its default element is too soft.** `mechanics.finite_strain_plasticity3d` on ten-node tetrahedra with the mean dilatation, its default, gave a bent part with one element through the thickness 1.2 to 2.7 times the true deflection without a word. It now reports `W-MEAN-DILATATION-SOFT` from the new `galerkin.finite_strain_plasticity3d.discarded_volume_change`; use at least 3 elements through the thickness. The engine called from Python issues a `SoftMeanDilatationWarning` by the same measure. No result changes. [Table and limits](docs/packages/simcase/mechanics_finite_plasticity3d.md#the-soft-element-warning).

## 한국어

- `galerkin`, `simcase`: **큰 변형 소성이 기본 요소가 너무 무를 때 알립니다.** `mechanics.finite_strain_plasticity3d`의 기본인 평균 팽창 10절점 사면체는 두께당 요소가 하나인 굽힘에서 처짐을 참값의 1.2~2.7배로 내면서도 아무 말이 없었습니다. 이제 새 `galerkin.finite_strain_plasticity3d.discarded_volume_change`로 재어 `W-MEAN-DILATATION-SOFT`를 냅니다. 두께당 요소를 3개 이상 두십시오. Python에서 엔진을 직접 부르면 같은 값으로 `SoftMeanDilatationWarning`을 냅니다. 결과는 바뀌지 않습니다. [표와 한계](packages/simcase/mechanics_finite_plasticity3d.md#너무-무른-요소의-경고).
