# Added

## English

- `simcase`: **sine-driven `em.transient_eddy3d` warns when its steps are too long, and `em.tm0_axisymmetric` when its mesh is too coarse.** Nothing said either: the loss or the voltage was up to 0.33 off at 8 to 100 steps a period, and S up to 0.19 off on coarse meshes. `W-TIME-STEP` gives the steps to take, from the closed form of the scheme's error, and on conducting saturable iron, whose loss comes in pulses, asks to double them; `W-WAVELENGTH-MESH` names the region and gives a size to try, from an estimate of the error of S. `--strict` stops on both. No result changes. [Time step](docs/packages/simcase/em_transient_eddy3d.md#is-the-time-step-short-enough), [TM0 ports](docs/packages/simcase/em_axisymmetric.md#tm0-ports-emtm0_axisymmetric).

## 한국어

- `simcase`: **정현 구동의 `em.transient_eddy3d`는 걸음이 너무 길 때, `em.tm0_axisymmetric`은 메시가 너무 거칠 때 경고합니다.** 지금까지는 말이 없어, 주기당 8–100걸음에서 손실이나 전압이 0.33까지, 거친 메시에서 S가 0.19까지 틀렸습니다. `W-TIME-STEP`은 시간 적분 오차의 닫힌 꼴에서 필요한 걸음 수를 말하며, 손실이 펄스로 몰리는 전도하는 포화 철에서는 걸음을 두 배로 늘려 견주라고 합니다. `W-WAVELENGTH-MESH`는 S의 오차 어림에서 원인이 되는 영역과 시도할 크기를 말합니다. `--strict`는 둘 다에서 멈춥니다. 결과는 바뀌지 않습니다. [시간 간격](packages/simcase/em_transient_eddy3d.md#시간-간격이-충분히-짧은가), [TM0 포트](packages/simcase/em_axisymmetric.md#tm0-포트emtm0_axisymmetric).
