# Fixed

## English

- `simcase`: a 3D solenoid in a part under 0.5 mm whose height is not a whole number of picometres is no longer refused as if its end cut the mesh. The geometry is rounded to picometres and the coil is not, and the check allowed less than that difference. [Coils](docs/packages/simcase/em_induction_heating3d.md#coils).

## 한국어

- `simcase`: 0.5 mm보다 작은 부품에서 높이가 피코미터의 정수배가 아닌 3D 솔레노이드를, 끝이 메시를 자르는 것으로 잘못 거부하지 않습니다. 형상은 피코미터로 반올림되고 코일은 그렇지 않은데, 검사가 그 차이보다 좁게 허용했습니다. [코일](packages/simcase/em_induction_heating3d.md#코일).
