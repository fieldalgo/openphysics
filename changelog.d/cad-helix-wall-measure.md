# Fixed

## English

- Studio CAD: the wall of a sweep along a helix is measured in closed form. Its area and centroid are exact to rounding (the kernel's integral was 1.2e-7 off and took 7.5 s for 20 turns), and a body whose faces are only helix walls and planes (each plane's edges on a wall) gets its exact bounding box; the kernel's was up to 1.6e-4 mm off, on some sides inside the solid. Every other body keeps the kernel's box.

## 한국어

- Studio CAD: 나선 스윕의 벽을 닫힌 식으로 잽니다. 넓이와 중심은 반올림 수준까지 정확합니다. 커널 적분은 1.2e-7 틀렸고 20바퀴에서 7.5 s 걸렸습니다. 면이 나선 벽과 평면뿐이고 각 평면의 모서리가 벽 위에 있는 바디는 정확한 경계 상자를 받습니다. 커널 상자는 최대 1.6e-4 mm 틀렸고, 어떤 쪽에서는 입체 안쪽에 있었습니다. 그 밖의 바디는 커널 상자를 그대로 씁니다.
