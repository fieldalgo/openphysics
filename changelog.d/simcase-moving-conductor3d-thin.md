# Added

## English

- `simcase`: **`em.moving_conductor3d` warns when a moving body has fewer than two elements through its thinnest axis (`W-MOVING-THIN`).** On a 4 mm copper plate under a coil, with 5 mm cells in the plane, the drag was +12.2 % with one element through and +3.6 % with two, and nothing said so. The count is not a bound: a 10 mm plate with two 5 mm elements through was +16.3 % without the warning. The page now says when two coils of opposite current brake (side by side; coaxial above and below they nearly cancel), and that flux walls short-circuit a plate in a uniform field (σ v B² V). [3D moving conductors](docs/packages/simcase/em_moving_conductor3d.md).

## 한국어

- `simcase`: **`em.moving_conductor3d`는 움직이는 몸의 가장 얇은 축 방향 요소가 둘보다 적으면 경고합니다(`W-MOVING-THIN`).** 코일 아래 4 mm 구리판에서 평면 셀이 5 mm일 때, 끌림은 두께 방향 요소 하나에서 +12.2 %, 둘에서 +3.6 %였는데 아무것도 알리지 않았습니다. 개수는 상한이 아닙니다: 두께 방향에 5 mm 요소 둘인 10 mm 판은 경고 없이 +16.3 %였습니다. 페이지는 이제 반대 전류의 두 코일이 언제 브레이크가 되는지(나란할 때; 위·아래 동축이면 거의 상쇄됨), 그리고 균일한 장에서 자속 벽이 판을 단락시킨다는 것(σ v B² V)을 말합니다. [3D 이동 도체](packages/simcase/em_moving_conductor3d.md).
