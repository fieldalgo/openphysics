# Added

## English

- New document type `electric.steady3d`: steady DC conduction on one `3d` component. It is the conduction of `joule.steady3d` without the heat solve: one constant conductivity per material and fixed potentials on outer faces. It saves the potential, the electric field, the current density and the Joule power density, and reports the current of each terminal, the resistance between two terminals and the Joule power. For the same geometry, materials, potentials and mesh block its arrays equal the electric arrays of a `joule.steady3d` document bit for bit. The keys of a heat solve are refused by name. The command line and Python run it (`python -m simcase example electric_strip3d`); Studio does not. With it the built-in kind `joule3d` no longer declares a `temperature` output port, because a port is what every document of a kind saves: the provider manifest, and Studio's Add physics list with it, show `joule.steady3d` and `joule.transient3d` without that port. Their results and files are unchanged. See [steady electric conduction on a 3D component](docs/packages/simcase/electric_steady3d.md).

## 한국어

- 새 문서 유형 `electric.steady3d`: `3d` 구성 요소 하나의 정상 DC 전도입니다. `joule.steady3d`의 전도에서 열 풀이를 뺀 것으로, 재료마다 상수 전도도 하나와 외부 면의 고정 전위를 받습니다. 전위, 전기장, 전류 밀도, Joule 전력 밀도를 저장하고 단자마다의 전류, 두 단자 사이의 저항, Joule 전력을 알립니다. 형상, 재료, 전위, 메시 블록이 같으면 배열이 `joule.steady3d` 문서의 전기 배열과 비트 단위로 같습니다. 열 풀이의 키는 이름을 대며 거부합니다. 명령줄과 Python에서 실행하며(`python -m simcase example electric_strip3d`), Studio는 실행하지 않습니다. 이와 함께 내장 종류 `joule3d`는 `temperature` 출력 포트를 더는 선언하지 않습니다. 포트는 그 종류의 모든 문서가 저장하는 것이기 때문입니다. 그래서 공급자 목록과, 그것을 보여 주는 Studio의 물리 추가 목록에서 `joule.steady3d`와 `joule.transient3d`에 그 포트가 보이지 않습니다. 두 유형의 결과와 파일은 그대로입니다. [3D 구성 요소의 정상 전기 전도](packages/simcase/electric_steady3d.md)를 보십시오.
