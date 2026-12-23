# Added

## English

- `simcase`: **Liquid-metal flow in a magnetic field as a document.** `flow.mhd_duct2d` takes the section of a straight duct (pressure gradient or flow rate; thin, solid or perfectly conducting walls; symmetry sides) and `flow.mhd2d` plane flow with or without inertia, in a uniform field in the plane or normal to it. The summary has the Hartmann number, powers, electrode currents and the cells across each boundary layer; a warning about a layer with too few cells writes out the `mesh.controls` entry to add. Registered before they were judged and met: Hunt's duct at Hartmann number 100 within 1.1e-4 in the flow rate, solid walls within 4.5e-5, and equality with hand-written engine calls. Good to a Hartmann number of about 500 for a duct with sides about equal. Not covered: varying fields, heat, turbulence, 3D, Studio. Four examples `mhd_*`. [Liquid-metal documents](docs/packages/simcase/mhd2d.md).

## 한국어

- `simcase`: **자기장 속 액체금속 유동을 문서로 풉니다.** `flow.mhd_duct2d`는 곧은 관로의 단면을(압력 기울기나 유량, 얇은·고체·완전 전도 벽, 대칭면), `flow.mhd2d`는 관성이 있거나 없는 평면 유동을 받습니다. 자기장은 균일하고 면 안에 있거나 면에 수직입니다. 요약에 Hartmann 수, 전력, 전극 전류, 경계층마다의 칸 수가 있고, 칸이 모자란 층의 경고는 더할 `mesh.controls` 항목을 써 줍니다. 판정 전에 등록한 기준을 충족합니다: Hartmann 수 100인 Hunt의 관로에서 유량 1.1e-4, 고체 벽 4.5e-5, 직접 쓴 엔진 호출과 같은 결과. 두 변이 비슷한 관로에서 Hartmann 수 약 500까지 쓸 수 있습니다. 변하는 자기장, 열, 난류, 3D, Studio는 다루지 않습니다. 예제는 `mhd_*` 넷입니다. [액체금속 문서](packages/simcase/mhd2d.md).
