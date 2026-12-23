# Fixed

## English

- CAD meshing: **a spindle-torus face that the torus lattice cannot lay is sampled by projection, as before the lattice, instead of being refused `surface`.** The lattice's eligibility test now applies the fill's own conditions (the outer sheet, every boundary point short of the axis), so it no longer accepts a face that the fill then refuses. The step on a spindle torus is now finite (it took the root of a negative radius and fell back to h).

## 한국어

- CAD 메시: **토러스 격자에 놓을 수 없는 스핀들 토러스 면을 `surface`로 거부하지 않고, 격자 이전처럼 투영으로 표본을 뜹니다.** 격자 적격 검사가 이제 채우기 자신의 조건(바깥 겹, 모든 경계점이 축에 닿지 않음)을 적용하므로, 채우기가 거부할 면을 받아들이지 않습니다. 스핀들 토러스의 간격도 이제 유한합니다(음수 반지름의 제곱근을 취해 h로 돌아갔습니다).
