# Fixed

## English

- `meshloom`: **refinement no longer runs without end where two new points take each other out.** On a public CAD part (NIST FTC-07, AP242) at the default size it put in the same two points in turn, over 100,000 times in seven minutes, until Studio stopped it for time. A point is now put back where one was lost at most 16 times. The part meshes now, with 391,144 tetrahedra.

## 한국어

- `meshloom`: **새로 넣은 두 점이 서로를 없애는 곳에서 세분이 이제 끝없이 돌지 않습니다.** 공개 CAD 부품(NIST FTC-07, AP242)을 기본 크기로 메시하면 같은 두 점을 번갈아 7분에 10만 번 넘게 넣다가 Studio가 시간 한도로 멈췄습니다. 이제 점을 잃은 자리에는 많아야 16번까지 다시 넣습니다. 이 부품은 이제 사면체 391,144개로 메시됩니다.
