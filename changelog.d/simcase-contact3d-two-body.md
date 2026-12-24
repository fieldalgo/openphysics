# Added

## English

- `simcase`: **`mechanics.contact3d` slides two elastic bodies over each other, takes per-row prescribed displacements, and keeps the rows of a path that stops.** `load_path.prescribed_displacement.<key>` gives a held face's absolute displacement per row (not scaled by the factor; with `sliding: "large"` only), so a body can be pressed, then slid; a node two names hold with values that differ at a row is refused by name. Two blocks give the engine's arrays bit for bit, the exact uniform state when carried together, |λ_t| = μλ_n at every node in full slip, and the same forces when both are moved further. A rigid surface's reach follows the column. When a later row does not settle, the run ends with `E-PATH-STOPPED` and keeps the converged rows (`simcase run` writes them, Studio shows them); galerkin's `ContactConvergenceError` of the large-sliding solvers now carries them as `result`. The cost bound counts the faces of body pairs. Example `two_blocks_sliding`. [Contact documents](docs/packages/simcase/mechanics_contact3d.md#large-sliding).

## 한국어

- `simcase`: **`mechanics.contact3d`가 두 탄성 몸체를 서로 미끄러뜨리고, 행별 지정 변위를 받으며, 멈춘 경로의 행을 남깁니다.** `load_path.prescribed_displacement.<key>`가 행마다 잡힌 면의 절대 변위를 줍니다(하중계수를 곱하지 않음, `sliding: "large"`에서만). 그래서 몸체를 누른 뒤 옮길 수 있고, 두 이름이 잡는 절점의 값이 어느 행에서 다르면 이름으로 거부합니다. 두 블록은 엔진의 배열과 비트까지 같고, 함께 옮기면 정확한 균일 상태를, 완전 미끄럼에서는 절점마다 |λ_t| = μλ_n을, 둘을 더 옮겨도 같은 힘을 줍니다. 강체 면이 덮는 범위는 열을 따릅니다. 뒤의 행이 자리 잡지 않으면 실행은 `E-PATH-STOPPED`로 끝나며 자리 잡은 행을 남깁니다(`simcase run`이 쓰고 Studio가 보여 줌); galerkin 대미끄러짐 풀이기의 `ContactConvergenceError`가 이제 그 행들을 `result`로 지닙니다. 비용 한계는 몸체 쌍의 면을 셉니다. 예제 `two_blocks_sliding`. [접촉 문서](packages/simcase/mechanics_contact3d.md#대미끄러짐).
