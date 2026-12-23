# Fixed

## English

- `galerkin`: **enclosed flows no longer refuse a wall that slides along itself.** With velocity prescribed on the whole boundary, the 2D, axisymmetric and 3D Stokes and Navier–Stokes solvers compared the net flux with `int |u . n|` alone. Along a sliding wall that integral is itself rounding, so a lid whose nodes were off by 1e-16, or most turned meshes, stopped with "must carry zero net flux". A flux within what rounded coordinates can make now passes too; a small inlet beside a sliding wall is still refused. When the flux is tiny beside the moving walls, the error now suggests rounded mesh coordinates as the cause. Inputs that were accepted before give the same bits. [What counts as zero](docs/packages/galerkin/stokes.md#inputs).

## 한국어

- `galerkin`: **닫힌 유동이 자기 방향으로 미끄러지는 벽을 더는 거부하지 않습니다.** 경계 전체에 속도를 주면 2D·축대칭·3D의 Stokes와 Navier–Stokes 풀이는 순유량을 `int |u . n|`과만 비교했습니다. 미끄러지는 벽에서는 이 적분도 반올림 오차입니다. 그래서 절점이 1e-16만 어긋난 덮개나 대부분의 돌린 메시가 «순유량이 0이어야 한다»는 오류로 멈췄습니다. 이제 좌표의 반올림으로 생길 수 있는 유량도 통과합니다. 미끄러지는 벽 옆의 작은 유입구는 계속 거부합니다. 유량이 움직이는 벽에 견주어 아주 작으면, 오류 문장이 좌표가 반올림된 메시일 수 있다고 알려 줍니다. 전에 받아들이던 입력의 결과는 비트까지 같습니다. [무엇을 0으로 보는가](packages/galerkin/stokes.md#입력).
