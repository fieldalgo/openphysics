# Fixed

## English

- `simcase`: **a `mechanics.contact2d` rigid line perpendicular to its slave is refused by name.** Such a line gave the polyline a zero-length segment, and galerkin's raw `ValueError` ("RigidSurface2D nodes must not repeat consecutively") escaped the run; it is now `E-DOMAIN` at `contact.<pair>.rigid_line.normal`. [Rigid line](docs/packages/simcase/mechanics_contact2d.md).

## 한국어

- `simcase`: **종속면에 수직인 `mechanics.contact2d` 강체 직선을 이름을 밝혀 거절합니다.** 그런 직선은 꺾은선에 길이 0인 선분을 만들었고, galerkin의 날것 `ValueError`("RigidSurface2D nodes must not repeat consecutively")가 실행 밖으로 나왔습니다. 이제 `contact.<pair>.rigid_line.normal`에서 `E-DOMAIN`입니다. [강체 직선](packages/simcase/mechanics_contact2d.md).
