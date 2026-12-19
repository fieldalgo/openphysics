# Added

## English

- `simcase`: **Studio's 3D screen sets up and shows Structure and Natural frequencies.** The heat page adds either one in place of the model's physics, at `physics.solid`, and keeps the geometry and materials as they are. The tree shows the elastic material (E, ν, and ρ for frequencies), the supports, the loads (traction, gauge pressure, body force) or the mode count, and Free. A structure run draws the deformed surface coloured by |u|, a displacement component, the von Mises stress or a stress component, with its values (largest displacement, von Mises stress per region, reactions, strain energy). A natural frequency run lists every mode's frequency and residual, draws the chosen mode's shape on the deformed surface in relative units, and exports `frequencies.csv` and the mode's shape from the record. Both kinds save in a version 2 project and are compared pair by pair; an older Studio refuses such a file in its own words. [Studio 3D](docs/packages/simcase/studio_3d.md#on-the-screen).

## 한국어

- `simcase`: **Studio 3D 화면에서 구조와 고유진동수를 설정하고 봅니다.** 열 페이지에서 둘 중 하나를 모델의 물리 대신 `physics.solid`로 추가하고, 형상과 재료는 그대로 둡니다. 트리는 탄성 재료(E, ν, 진동수는 ρ도), 지지, 하중(표면력, 게이지 압력, 체적력) 또는 모드 수, 자유 면을 보입니다. 구조 실행은 변형된 표면을 |u|, 변위 성분, von Mises 응력 또는 응력 성분으로 칠하고 값(최대 변위, 영역별 von Mises 응력, 반력, 변형 에너지)을 보입니다. 고유진동수 실행은 모든 모드의 진동수와 잔차를 나열하고, 고른 모드의 모양을 변형된 표면에 상대 단위로 그리며, 기록에서 `frequencies.csv`와 그 모드의 모양을 내보냅니다. 두 종류 모두 버전 2 프로젝트로 저장하고 쌍으로 비교합니다. 이전 Studio는 그런 파일을 자기 말로 거부합니다. [Studio 3D](packages/simcase/studio_3d.md#화면에서).
