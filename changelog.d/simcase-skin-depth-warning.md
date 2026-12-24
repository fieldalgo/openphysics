# Added

## English

- `simcase`: **`em.eddy_current3d`, `em.induction_heating3d` and sine-driven `em.transient_eddy3d` warn when a conductor's mesh is too coarse for its skin depth.** Nothing said so: of 180 random rods 81 had a loss, resistance, inductance or temperature rise off by more than 0.05 for it, up to 0.37 in the first hunt. A run now weighs (h/δ)² by the loss of each element and reports `W-SKIN-DEPTH` with a size to try; `--strict` stops on it. The two harmonic kinds also estimate the error of the loss from the jumps of the field and the volume that a curved body's mesh lacks: on new documents none of 63 wrong ones is silent. `em.transient_eddy3d` does not see elements that are long against the conductor itself. No result changes. [Is a conductor's mesh fine enough for its skin depth?](docs/packages/simcase/em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth).

## 한국어

- `simcase`: **도체의 메시가 표피 깊이에 비해 거칠면 `em.eddy_current3d`, `em.induction_heating3d`, 정현 구동의 `em.transient_eddy3d`가 경고합니다.** 지금까지는 아무 말이 없어, 난수 막대 180개 중 81개의 손실, 저항, 인덕턴스나 온도 상승이 이 때문에 0.05 넘게, 첫 표본에서 많게는 0.37까지 틀렸습니다. 이제 실행이 요소마다 (h/δ)²를 손실로 가중해 `W-SKIN-DEPTH`와 시도할 크기를 알리고, `--strict`는 그때 멈춥니다. 조화 해석인 두 종류는 장이 뛰는 크기와 굽은 물체의 메시가 잃은 부피로 손실의 오차도 셈하며, 새 문서에서 틀린 63개를 모두 경고했습니다. `em.transient_eddy3d`는 도체 자체의 크기에 비해 긴 요소를 보지 못합니다. 결과는 바뀌지 않습니다. [도체의 메시가 표피 깊이에 비해 충분히 고운가?](packages/simcase/em_magnetic3d.md#도체의-메시가-표피-깊이에-비해-충분히-고운가).
