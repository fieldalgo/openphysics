# Added

## English

- `simcase` Studio: **Large-strain plasticity in the 3D model, with its load-path curve.** `mechanics.finite_strain_plasticity3d` documents run in Studio's 3D model (Add Large-strain plasticity): the element order, the mean dilatation, curved cavity faces and the acknowledgement of `W-P1-LOCKING` are rows of the tree; u, the equivalent plastic strain and det F are shown at every converged load factor, the stresses at the last. A force–displacement curve drawn from the kind's own table (its axes are menus over the columns; a click on a dot shows that load step) downloads as the same `force_displacement.csv` that `simcase.run` writes. A path that stops ends the run as *stopped*, never *done*: a banner names the load factor reached and the target, the converged part is shown, a project keeps it stopped and Compare refuses it. Plasticity and frictional contact runs draw the same curve from their steps (a frictional run's steps now carry the reaction by name); large deformation draws the strain energy. [Studio 3D](docs/packages/simcase/studio_3d.md#large-strain-plasticity-and-the-load-path-curve).

## 한국어

- `simcase` Studio: **3D 모델의 대변형 소성과 하중 경로 곡선.** `mechanics.finite_strain_plasticity3d` 문서를 Studio의 3D 모델에서 실행합니다(Add Large-strain plasticity). 요소 차수, 평균 팽창, 곡면 공동 면, `W-P1-LOCKING`의 인정이 트리의 줄이며, u, 등가 소성 변형률, det F는 수렴한 하중 계수마다, 응력은 마지막 계수에서 보입니다. 종류 자체의 표에서 그린 힘–변위 곡선(축은 열의 메뉴; 점을 누르면 그 하중 단계)은 `simcase.run`이 쓰는 것과 같은 `force_displacement.csv`로 내려받습니다. 멈춘 경로는 실행을 *stopped*로 끝내며 *done*이 아닙니다: 배너가 도달한 하중 계수와 목표를 밝히고, 수렴한 부분을 보이며, 프로젝트는 멈춘 채로 두고 비교는 거부합니다. 소성과 마찰 접촉 실행은 단계에서 같은 곡선을 그리고(마찰 실행의 단계는 이제 이름별 반력을 담음), 대변형은 변형 에너지를 그립니다. [Studio 3D](packages/simcase/studio_3d.md#대변형-소성과-하중-경로-곡선).
