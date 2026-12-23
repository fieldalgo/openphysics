# Added

## English

- `galerkin.electrochemistry`: a solution reports `rounding_floor_excess` per current row group (the electrolyte's and the porous solids'): the rounding floor of the terms at their absolute level over the rows' own scale, so that it shows when the floor set the scale. Above `_rounding_floor.WARN_EXCESS` (1e6, the buoyant engines' threshold) it adds a "rounding limits the resolution" warning that names the potential difference and the electrode. `simcase`'s electrochemistry kinds carry it into the summary, print it in the run log when it binds, and raise `W-ROUNDING-RESOLUTION`. Both electrodes set by currents at U = 3.9 V: 3055, no warning; with a 1e6 S/m solid: 3.05e7 and the warning.

## 한국어

- `galerkin.electrochemistry`: 해가 전류 행 묶음마다(전해질의 것과 다공성 고체의 것) `rounding_floor_excess`를 알립니다. 절대 수준 항의 반올림 바닥을 행 자신의 크기로 나눈 값이므로, 바닥이 크기를 정한 때가 보입니다. `_rounding_floor.WARN_EXCESS`(1e6, 부력 엔진과 같은 문턱)를 넘으면 전위 차이와 전극을 밝히는 "rounding limits the resolution" 경고를 더합니다. `simcase`의 전기화학 종류는 이를 요약에 싣고, 바닥이 정할 때 실행 기록에 출력하며, `W-ROUNDING-RESOLUTION`을 냅니다. 두 전극을 전류로 정하고 U = 3.9 V이면 3055이고 경고가 없으며, 고체가 1e6 S/m이면 3.05e7이고 경고가 납니다.
