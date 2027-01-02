# Changed

## English

- Studio: a 3D chain can be stopped while its meshes are made, which takes tens of seconds near the size limit; the stop used to act only when all of them were ready. The Study sequence, the sweep page and `simcase run` say whose mesh is being made, and `multiphysics.run` gives a `physics_preparing` event before it. Answers and saved files are as before. See [Run and Stop](docs/packages/simcase/workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress).

## 한국어

- Studio: 3D 사슬을 메시를 만드는 동안에도 멈출 수 있습니다. 크기 한도에 가까우면 메시에 수십 초가 걸리는데, 전에는 메시가 다 만들어져야 멈췄습니다. Study sequence와 sweep 페이지와 `simcase run`이 누구의 메시를 만드는지 알리고, `multiphysics.run`은 그 앞에 `physics_preparing` 사건을 줍니다. 답과 저장되는 파일은 그대로입니다. [실행과 멈춤](packages/simcase/workspace.md#3d-사슬-전기전도--열--열응력)을 보십시오.
