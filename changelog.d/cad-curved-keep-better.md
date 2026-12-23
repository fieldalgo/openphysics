# Fixed

## English

- Studio CAD: in a curved second-order study, **inner nodes are moved only where that helps**. The step that moves them starts at poorly shaped elements and was kept whenever no element folded, even if the worst element became worse. Now, where nothing folded before, the move is kept only if the smallest value of the whole mesh rises. Of 91 meshes of public parts and chip packages, 4 change, all of one part, with the same smallest value as before.

## 한국어

- Studio CAD: 곡선 2차 요소 스터디에서 **안쪽 절점을 도움이 될 때만 옮깁니다**. 절점을 옮기는 단계는 모양이 나쁜 요소에서 시작하는데, 접힌 요소만 없으면 가장 나쁜 요소가 더 나빠져도 옮긴 결과를 썼습니다. 이제 옮기기 전에 접힌 요소가 없었다면 메시 전체의 최솟값이 커질 때만 옮긴 결과를 씁니다. 공개 부품과 칩 패키지의 메시 91개 가운데 4개가 바뀌며, 모두 한 부품이고 최솟값은 전과 같습니다.
