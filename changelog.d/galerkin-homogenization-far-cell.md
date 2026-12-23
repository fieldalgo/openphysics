# Fixed

## English

- galerkin: **the effective tensors of a periodic cell no longer depend on where the cell is drawn.** `homogenize_conductivity` and `homogenize_elasticity` added the macroscopic field in absolute coordinates, so a cell far from the origin lost digits without a warning: a 10 µm cell drawn 100 mm away had a conductivity wrong by up to 6.5e-4 (2D and 3D, also in homogenization documents). The field is now measured from the cell's corner. A cell whose lower corner is the origin gives the same bits as before.

## 한국어

- galerkin: **주기 셀의 유효 텐서가 이제 셀을 그린 위치에 따라 달라지지 않습니다.** `homogenize_conductivity`와 `homogenize_elasticity`가 거시 장을 절대 좌표로 더해, 원점에서 먼 셀은 경고 없이 자릿수를 잃었습니다. 100 mm 떨어져 그린 10 µm 셀의 열전도도가 6.5e-4까지 틀렸습니다(2D와 3D, 균질화 문서 포함). 이제 셀의 모서리에서 잽니다. 아래 모서리가 원점인 셀은 이전과 비트까지 같습니다.
