# Changed

## English

- meshloom: **segment recovery lists a piece's candidate split references from both ends' stars in one pass, deduplicated by a vertex stamp,** instead of sorting each star's neighbours and then their union. On the synthetic fan input at 3e5 faces this step falls from 8.9 to 6.2 s in one profiled run. The choice among the candidates breaks ties by vertex number, so split points and meshes are unchanged.

## 한국어

- meshloom: **선분 복원은 조각을 나눌 기준 후보를 양 끝 star에서 한 번에 모으고, 정점 표식으로 중복을 없앱니다.** 그동안은 각 star의 이웃을 정렬한 뒤 그 합집합을 다시 정렬했습니다. 면 3e5개 합성 fan 입력에서 이 단계가 8.9 s에서 6.2 s로 줄었습니다(프로파일 한 번). 후보 중 선택은 동점이면 정점 번호로 가르므로 나누는 점과 메시는 같습니다.
