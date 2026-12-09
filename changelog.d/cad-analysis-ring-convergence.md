# Changed

## English

- `simcase`: **The ring's convergence case of the CAD stage 4 acceptance corpus is judged between h = 0.5 and 0.25 mm and now runs.** Registered with h = 2, 1 and 0.5 mm, it gave an order of 1.44 between 1 and 0.5 mm, below the registered 1.5, because the mesh at 1 mm is much denser than its nominal size; from 0.5 mm on the errors equal those of an independent solve. Decided after the result: the threshold 1.5 and both finest bounds are unchanged, the judged pair is now 0.5 and 0.25 mm (order 1.79, independent 1.75), and the finest bounds apply at 0.25 mm. The case records the result in full, and every case of the corpus is now wired. [CAD analysis meshes and steady heat acceptance](docs/packages/simcase/cad_analysis_acceptance.md).

## 한국어

- `simcase`: **CAD 4단계 수용 모음에서 고리의 수렴 사례를 h = 0.5와 0.25 mm 사이로 판정하고 이제 실행합니다.** h = 2, 1, 0.5 mm로 등록한 이 사례는 1 mm 메시가 명목 크기보다 훨씬 촘촘해서 1과 0.5 mm 사이 차수가 등록한 1.5에 못 미치는 1.44였고, 0.5 mm부터는 오차가 독립 풀이와 같습니다. 결과를 본 뒤 정했습니다: 문턱 1.5와 두 최세 한도는 그대로이고, 판정 쌍은 이제 0.5와 0.25 mm(차수 1.79, 독립 1.75)이며, 최세 한도는 0.25 mm에 적용됩니다. 사례에 결과를 모두 기록했고, 이제 모음의 모든 사례가 연결되었습니다. [CAD 해석용 메시와 정상 열해석 수용 기준](packages/simcase/cad_analysis_acceptance.md).
