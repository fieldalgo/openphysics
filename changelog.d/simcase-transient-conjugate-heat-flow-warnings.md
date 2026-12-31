# Fixed

## English

- `simcase`: **a transient conjugate heat document gives the steady kind's flow and corner warnings.** Its flow is the steady kind's, solved once, but `W-PRESSURE-DROP-MESH` and `W-PRESSURE-UNCERTAIN` were not given, nor `W-CONVECTION-CORNER`: the pressure drop of a channel 20, 6 or 3 mm long, which grows by 4.6 % to 17 % as the mesh is refined, was silent. They are now given with the steady kind's verdict and words, the corner judged on the last output's temperature, and the summary has the steady kind's `mesh_dependent_mean_pressure`. The shipped example accepts its pressure-drop warning, as the steady examples do. The temperatures are unchanged. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **과도 공액 열전달 문서가 정상 종류의 유동 경고와 모서리 경고를 냅니다.** 유동은 정상 종류의 것을 한 번 풀지만 `W-PRESSURE-DROP-MESH`, `W-PRESSURE-UNCERTAIN`, `W-CONVECTION-CORNER`가 나지 않아서, 메시를 세밀하게 할수록 4.6~17 % 커지는 길이 20, 6, 3 mm 채널의 압력 강하가 조용했습니다. 이제 정상 종류와 같은 판정과 말로 내고, 모서리는 마지막 출력의 온도로 판정하며, 요약에 정상 종류의 `mesh_dependent_mean_pressure`가 있습니다. 배포 예제는 정상 예제처럼 압력 강하 경고를 받아들입니다. 온도는 그대로입니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
