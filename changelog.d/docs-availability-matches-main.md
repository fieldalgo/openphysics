# Fixed

## English

- Docs: **the README and the overview say what the JSON runner and Studio run on main.** The availability table had "No" in the JSON column for kinds the runner registers (`em.electrostatics2d`, `mechanics.elasticity3d`, `mechanics.modes3d`, `mechanics.harmonic3d`, `mechanics.transient_thermoelastic3d`, `joule.transient3d`) and in the Studio column for the 3D kinds Studio's 3D view runs (`thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`) and for 2D Joule region documents; it now has rows for the 3D electrostatics, magnetostatics, axisymmetric, driven-guide, flow, acoustics, vibroacoustics, buckling, transient structural and piezoelectric documents and for the workspace's CAD studies, and links simcase's complete list of physics types. The current limits no longer say that 2D mechanics documents have no regions, that 2D transient heat has no flux or convection sides, or that Studio has no mechanics. No feature, number or limit changed. [Overview](docs/overview.md#where-each-feature-is-available).

## 한국어

- 문서: **README와 도구 개요가 main에서 JSON 실행기와 Studio가 실제로 실행하는 것을 말합니다.** 기능별 사용 경로 표는 실행기가 등록한 종류(`em.electrostatics2d`, `mechanics.elasticity3d`, `mechanics.modes3d`, `mechanics.harmonic3d`, `mechanics.transient_thermoelastic3d`, `joule.transient3d`)의 JSON 열과, Studio의 3D 보기가 실행하는 3D 종류(`thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`)와 2D Joule 영역 문서의 Studio 열에 "미지원"을 적고 있었습니다. 이제 3D 정전기, 정자기, 축대칭, 구동 도파관, 유동, 음향, 진동음향, 좌굴, 과도 구조, 압전 문서와 workspace의 CAD study 행이 있고, simcase의 전체 physics 종류 목록으로 연결합니다. 현재 한계는 더 이상 2D 기계해석 문서에 영역이 없다거나, 2D 과도 열전도에 열유속·대류 변이 없다거나, Studio에 기계해석이 없다고 말하지 않습니다. 기능, 수치, 한계는 바뀌지 않았습니다. [도구 개요](overview.md#기능별-사용-경로).
