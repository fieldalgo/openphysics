# Changed

## English

- meshloom: **segment recovery keeps the next round's segments as flags and lists a new point's neighbours without sorting**, instead of inserting each neighbour's segments into an ordered tree. The round still visits its segments in increasing order. On the synthetic fan input at 1e5 faces, segment recovery falls from about 9.0 to 7.7 s (two alternated profiled runs each). Split points and meshes are unchanged.

## 한국어

- meshloom: **선분 복원은 다음 라운드의 선분을 표식으로 모으고, 새 점의 이웃을 정렬 없이 나열합니다.** 그동안은 이웃마다 선분을 순서 트리에 넣었습니다. 라운드는 여전히 선분을 번호 순으로 봅니다. 면 1e5개 합성 fan 입력에서 선분 복원이 약 9.0 s에서 7.7 s로 줄었습니다(번갈아 프로파일 두 번씩). 나누는 점과 메시는 같습니다.
