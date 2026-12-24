# Fixed

## English

- `simcase`: **`em.moving_conductor3d` warns of the loss that the mesh makes of a field along the spin axis.** Such a field drives no current in a body of revolution, but the linear potential leaves a loss that falls only as h²: up to 81 % off, in silence, on random spheres. The run now computes that loss from the field it solved in the body, magnetic or not, and reports `W-MOVING-AXIAL-FIELD` where it is more than 5 % of the rest; `--strict` stops on it, and `accept` acknowledges it. The documentation blamed the flat facets, which is corrected. No result changes. [Limitations](docs/packages/simcase/em_moving_conductor3d.md#limitations).

## 한국어

- `simcase`: **`em.moving_conductor3d`가 회전축 방향 자기장에서 메시가 만든 손실을 경고합니다.** 이런 장은 회전체에 전류를 흘리지 않지만, 선형 퍼텐셜이 남기는 손실이 h²로만 줄어 난수 구에서 말없이 81 %까지 틀렸습니다. 이제 실행이 풀이에서 나온 몸 안의 자기장으로(자성체에서도) 그 손실을 계산해 나머지의 5 %를 넘으면 `W-MOVING-AXIAL-FIELD`를 알리고, `--strict`는 그때 멈추며 `accept`로 인정할 수 있습니다. 문서가 평평한 면을 원인으로 적은 것도 고쳤습니다. 결과는 바뀌지 않습니다. [한계](packages/simcase/em_moving_conductor3d.md#한계).
