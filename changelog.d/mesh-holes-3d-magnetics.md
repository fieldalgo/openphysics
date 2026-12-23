# Fixed

## English

- `galerkin`: **3D magnetic solves no longer return wrong values for a current through a hole of the mesh.** `solve_magnetostatics_3d`, `inductance_matrix_3d`, `solve_eddy_current_3d` and `solve_transient_eddy_current_3d` gave numbers such as -1.6e7 H when a coil passed through a void shaped like a ring. They now refuse it with its ampere-turns; other loads on such a mesh are solved. Every direct solve must also reach a relative residual of 1e-3. Results on meshes without a hole are unchanged to the last byte.

## 한국어

- `galerkin`: **전류가 메시의 구멍을 지날 때 3D 자기장 풀이가 틀린 값을 내지 않습니다.** 코일이 고리 모양의 빈 곳을 지나면 `solve_magnetostatics_3d`, `inductance_matrix_3d`, `solve_eddy_current_3d`, `solve_transient_eddy_current_3d`가 -1.6e7 H 같은 값을 냈습니다. 이제 암페어 턴과 함께 거부하며, 같은 메시의 다른 하중은 풉니다. 모든 직접 풀이는 상대 잔차 1e-3에도 닿아야 합니다. 구멍 없는 메시의 결과는 마지막 바이트까지 그대로입니다.
