# Changed

## English

- `galerkin`: **`far_field_pattern_3d` is about fifteen times faster, and `radiated_electric_field_3d` too with many points.** The equivalence surface is integrated once, not for every direction. The fields differ from before by rounding (1.2e-15 of the largest) ([3D radiation](docs/packages/galerkin/radiation3d.md)).

## 한국어

- `galerkin`: **`far_field_pattern_3d`가 약 열다섯 배 빨라졌고, 점이 많으면 `radiated_electric_field_3d`도 빨라집니다.** 등가 면의 적분을 방향마다가 아니라 한 번만 합니다. 값은 반올림만큼(가장 큰 값의 1.2e-15) 달라집니다([3D 복사](packages/galerkin/radiation3d.md)).
