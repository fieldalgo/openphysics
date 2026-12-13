# Fixed

## English

- Studio CAD: free-form faces and edges sample for meshing several times faster, with the same PLC. The worker starts each search for a sample point's surface parameters from a grid of the face's own points (the kernel otherwise evaluates up to 16,384 surface points per search), reads a face's rectangular trim from its boundary where the kernel's parameter span is wrong (a 20-turn helix's wall), takes a foot past a closed side of the rectangle back by a period, measures a chord along an edge from the edge's curve only, and measures a chord's distance from a free-form edge by Newton steps on the edge's curve. A sweep along a 20-turn helix meshes at h 1 mm in about 2 s (was 29 s) and at a curve tolerance of 0.01 mm and h 0.5 mm in 14 s, which failed before; NIST CTC-05 at h 10 mm in 15 s (was 20 s).

## 한국어

- Studio CAD: 자유 곡면과 그 모서리를 메시용으로 표본 추출하는 속도가 몇 배 빨라졌고, PLC는 같습니다.
  - 작업기는 표본 점의 곡면 매개변수를 찾을 때 면의 점 격자에서 시작합니다. 그러지 않으면 커널이 찾을 때마다 곡면 점을 최대 16,384개 평가합니다.
  - 커널의 매개변수 범위가 틀린 면(20바퀴 나선 벽)은 경계에서 직사각형 trim을 읽습니다.
  - 닫힌 변을 넘은 foot은 한 주기만큼 되돌립니다.
  - 모서리 위 현은 모서리 곡선으로만 잽니다.
  - 자유 곡선 모서리와 현 사이 거리는 곡선 위 Newton 단계로 잽니다.
  - 그 결과 20바퀴 나선 스윕은 h 1 mm에서 약 2 s(전에는 29 s), 곡선 허용치 0.01 mm·h 0.5 mm에서 14 s에 메시됩니다(후자는 전에는 실패했습니다). NIST CTC-05는 h 10 mm에서 15 s(전에는 20 s)입니다.
