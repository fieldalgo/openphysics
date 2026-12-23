# Changed

## English

- `meshloom`: **two vertices with more than 32 segments each no longer get protective points when a segment joins them**, as on a strip whose two long sides are divided differently. The points of one split the segments of the other in turn: a plate given by 168 points got 88,753 nodes in 42 s, and now gets 4,168 in 0.3 s. Lone fan centres are protected as before, and so are joined ones with more than 1024 segments or with less than 0.028 degrees between two of them. [Segment recovery](docs/packages/meshloom/overview.md)

## 한국어

- `meshloom`: **선분이 32개보다 많이 모이는 꼭짓점 둘이 선분 하나로 이어져 있으면 이제 보호점을 넣지 않습니다.** 긴 두 변이 다르게 나뉜 띠가 그런 경우입니다. 한쪽의 점이 다른 쪽의 선분을 나누고, 그것이 다시 이쪽을 나누었습니다. 점 168개로 된 판의 절점이 42초에 88,753개였고, 이제 0.3초에 4,168개입니다. 홀로 있는 부채꼴 중심은 전처럼 보호합니다. 이어져 있어도 선분이 1024개보다 많거나 두 선분 사이가 0.028도보다 좁으면 보호합니다. [선분 복원](packages/meshloom/overview.md)
