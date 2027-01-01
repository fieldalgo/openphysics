# Fixed

## English

- simcase: **A pair in contact over several CAD faces takes each face's own normal.** A pin touching a hole's wall and floor, a stepped pin, a rounded edge or two parts touching in two holes used to fit one surface to all the contact's points and solve with its wrong normals (a pin under 10 MPa reported 22 GPa and a 0.028 mm overlap). Each contact triangle now carries its pair of faces from the worker, each face is fitted on its own points, and a face whose fit misses its points or has too few of them takes its triangles' normals with `W-CONTACT-P1-CURVED` at order 1. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **여러 CAD 면에 걸쳐 접촉하는 짝이 면마다 제 법선을 씁니다.** 구멍의 벽과 바닥에 닿은 핀, 계단 핀, 둥글린 모서리, 구멍 두 곳에서 닿는 두 부품은 접촉의 모든 점에 곡면 하나를 맞추어 그 틀린 법선으로 풀었습니다(10 MPa 아래 핀이 22 GPa와 0.028 mm 겹침을 보고함). 이제 접촉 삼각형마다 worker에서 온 면 짝을 지니고, 면마다 제 점에 맞추며, 맞춤이 점에서 벗어나거나 점이 모자란 면은 그 삼각형의 법선을 쓰고 1차에서 `W-CONTACT-P1-CURVED`를 줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
