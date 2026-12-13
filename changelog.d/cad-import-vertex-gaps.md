# Fixed

## English

- Studio CAD: an imported STEP solid whose vertex is written up to 0.001 mm off its edges is now accepted. When the solid read fails the validity check, the worker moves such a vertex to the point its edges' curves share, ends the edges and their face curves there, and lists the move in the import's `repaired` record (`moved_vertices`, `largest_gap_mm`) before running the kernel's repair. The pinned kernel's repair alone left such a vertex off by more than the 0.0001 mm its check excuses, so a box with one vertex 0.0005 mm off was refused.

## 한국어

- Studio CAD: 꼭짓점이 모서리에서 0.001 mm 이내로 벗어나게 적힌 STEP 입체를 이제 가져올 수 있습니다. 읽은 입체가 유효성 검사에 실패하면, 작업기는 커널 repair 전에 그런 꼭짓점을 모서리 곡선들이 공유하는 점으로 옮기고, 모서리와 면 위 곡선의 끝도 거기로 맞춥니다. 옮긴 내용은 import의 `repaired` 기록(`moved_vertices`, `largest_gap_mm`)에 남습니다. 고정 커널의 repair만으로는 그런 꼭짓점이 검사가 허용하는 0.0001 mm보다 멀리 남아서, 꼭짓점 하나가 0.0005 mm 벗어난 상자가 거부되었습니다.
