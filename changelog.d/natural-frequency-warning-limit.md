# Changed

## English

- `galerkin`, `simcase`: **natural frequencies on linear tetrahedra are reported from about 8 % too high, not 12 %** (`LockingWarning`, `W-P1-LOCKING`). The estimate was right, but said nothing between the two: 14 of 70 parts with a frequency more than 10 % too high were silent. No result changes. [What was measured](docs/packages/galerkin/structural_modes3d.md).

## 한국어

- `galerkin`, `simcase`: **선형 사면체의 고유 진동수를 12 %가 아니라 약 8 % 높을 때부터 알립니다**(`LockingWarning`, `W-P1-LOCKING`). 추정은 맞았으나 그 사이에서는 말이 없어, 진동수가 10 % 넘게 높은 부품 70개 가운데 14개가 조용했습니다. 결과는 바뀌지 않습니다. [잰 값](packages/galerkin/structural_modes3d.md).
