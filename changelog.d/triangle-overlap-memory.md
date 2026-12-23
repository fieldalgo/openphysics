# Changed

## English

- `galerkin`: **checking a large 2D mesh for overlapping triangles takes less memory and time.** The check listed every pair of nearby triangles of the whole mesh before testing any. It now finds and tests them block by block and leaves out pairs whose coordinate boxes do not overlap, which cannot overlap themselves. On a graded mesh of 794,000 triangles the peak fell from 6.4 to 0.5 GB and the time from 61 to 22 s. Accepted meshes and results are unchanged.

## 한국어

- `galerkin`: **큰 2D 메시에서 삼각형 겹침을 검사할 때 메모리와 시간이 덜 듭니다.** 메시 전체의 가까운 삼각형 쌍을 모두 모은 뒤에 검사했습니다. 이제 묶음마다 찾아 바로 검사하고, 좌표 상자가 겹치지 않아 서로 겹칠 수 없는 쌍은 뺍니다. 삼각형 794,000개인 차등 메시에서 최고 메모리가 6.4에서 0.5 GB로, 시간이 61에서 22초로 줄었습니다. 받아들이는 메시와 결과는 그대로입니다.
