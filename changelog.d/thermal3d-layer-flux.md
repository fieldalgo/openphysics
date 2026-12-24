# Fixed

## English

- `galerkin`: **`solve_steady_heat_3d` no longer returns a wrong `heat_flux` inside a thin layer that conducts far better than its neighbours.** The heat balance and the residual were right to rounding while the flux inside the layer was not: of 2,353 random problems (conductivity ratios up to 1e12, layers down to 1e-6 of a cell) 10 were wrong by 4.4 % to 67 % there without a message, all at ratios of 8e6 and more. The heat that the temperature differences bring to each node is now added up, and where it does not balance to 1e-10 the flux comes from corrected differences: none is wrong by more than 1.1e-5 now, and no problem that was answered is refused. Temperatures and nodal rates of a direct solve are unchanged bit for bit, and so is the flux wherever the sums balance. Not covered: thermal contact, `element_order=2` and transient heat. [3D steady heat](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: **`solve_steady_heat_3d`가 이웃보다 훨씬 잘 통하는 얇은 층 안에서 틀린 `heat_flux`를 내지 않습니다.** 열수지와 잔차는 반올림까지 맞는데 층 안의 열유속만 틀렸습니다. 무작위 문서 2,353개(열전도율 비 1e12까지, 한 칸의 1e-6배까지 얇은 층) 중 10개가 층 안에서 4.4 %에서 67 %까지 말없이 틀렸고 모두 비 8e6 이상이었습니다. 이제 온도 차가 절점마다 나르는 열을 더해 보고, 1e-10까지 맞지 않으면 보정한 온도 차에서 열유속을 구합니다. 1.1e-5를 넘게 틀리는 것은 없고, 답을 내던 문서가 거부되는 일도 없습니다. 직접 풀이의 온도와 절점 열량은 비트까지 그대로이고, 합이 맞는 문서의 열유속도 그대로입니다. 접촉 열저항, `element_order=2`, 과도 열전달은 다루지 않습니다. [3D 정상 열](packages/galerkin/thermal3d.md).
