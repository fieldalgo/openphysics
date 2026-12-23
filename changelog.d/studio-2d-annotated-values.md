# Fixed

## English

- `simcase` Studio, 2D physics, Transient magnetics, Plates and shells and the multiphysics model: values written with an accepted warning (`{"value": …, "accept": …}`) showed as `[object Object]`, and in Transient magnetics applying a form unchanged dropped the reason. They show as the value and keep the reason until the value is changed. On the 2D flow page, velocities, tractions and the body force written `{"unit": …, "values": …}` showed as *undefined*. [Warnings of a run](docs/packages/simcase/workspace.md#warnings-of-a-run).
- `simcase`: an `element_size` of a 2D shape written `{"value": …, "accept": …}` ended the reader of a thermal document with regions in a `TypeError`.
- `simcase`: the words of `simcase validate`, and of the Particles and rays page, named a value written `{"value": …, "accept": …}` as `None` in some kinds; they name the value.
- `simcase` Studio, 3D time-dependent heat: a heat source's window is written with the study's own times and unit, so a time such as a third of a minute is no longer refused as *not a study time*. [Time dependent](docs/packages/simcase/studio_3d.md#time-dependent).

## 한국어

- `simcase` Studio의 2D 물리, 과도 자기, 판과 셸, 다중물리 모델: 경고를 받아들인 값(`{"value": …, "accept": …}`)이 `[object Object]`로 보였고, 과도 자기에서는 양식을 그대로 적용해도 까닭이 빠졌습니다. 이제 값으로 보이고, 값을 바꿀 때까지 까닭을 지닙니다. 2D 유동 화면에서 `{"unit": …, "values": …}`로 적은 속도, 견인력, 체적력이 *undefined*로 보이던 것도 고쳤습니다. [실행의 경고](packages/simcase/workspace.md#실행의-경고).
- `simcase`: 2D 도형의 `element_size`를 `{"value": …, "accept": …}`로 적으면 영역이 있는 열 문서의 읽기가 `TypeError`로 끝나던 것을 고쳤습니다.
- `simcase`: `simcase validate`와 입자와 광선 화면의 글이 일부 종류에서 `{"value": …, "accept": …}`로 적은 값을 `None`이라고 적던 것을 고쳤습니다.
- `simcase` Studio의 3D 시간 의존 열: 열원이 켜지는 구간을 해석 시각의 값과 단위 그대로 적습니다. 1/3분 같은 시각이 더는 *not a study time*으로 거부되지 않습니다. [시간 의존](packages/simcase/studio_3d.md#시간-의존).
