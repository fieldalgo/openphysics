# Fixed

## English

- Studio CAD: **a study's run with its own mesh reads as the current model's.** Results compared every run's mesh settings with the **Volume mesh** form, so a study whose own mesh differed from it listed its fresh run as *earlier model (changed: mesh)* and said there was no result of the current model. A study's run is now compared with the mesh its study asks for: the study's own mesh fields, and the form's settings for any field it leaves out, part by part for a run with several meshes, and for a sweep through the swept study. Changing the study's mesh, or a setting it takes from the form, still lists the run as earlier with *changed: mesh*; a run whose study is gone is compared as before. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- Studio CAD: **자기 메시를 가진 스터디의 실행이 현재 모델의 결과로 나옵니다.** 결과는 모든 실행의 메시 설정을 **체적 메시** 칸과 비교했습니다. 그래서 스터디의 메시가 그 칸과 다르면 방금 끝난 실행도 *이전 모델 (바뀐 것: 메시)*로 나오고, 현재 모델의 결과가 없다고 했습니다. 이제 스터디의 실행은 스터디가 정한 메시와 비교합니다. 스터디의 메시 항목이고, 비워 둔 항목은 그 칸의 설정입니다. 메시가 여럿인 실행은 부분마다, 스윕은 스윕하는 스터디를 거쳐 비교합니다. 스터디의 메시나 스터디가 그 칸에서 가져오는 설정을 바꾸면 여전히 *바뀐 것: 메시*와 함께 이전 실행으로 나옵니다. 스터디가 지워진 실행은 전처럼 비교합니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
