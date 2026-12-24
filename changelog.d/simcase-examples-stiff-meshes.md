# Changed

## English

- `simcase`: **the shipped 3D structural examples no longer have meshes that are 17 to 34 % too stiff in bending, or say that they are.** Linear tetrahedra lock in bending, and a user copies an example's mesh. `response_spectrum_cantilever` is on 7.3 mm instead of 25 mm (first frequency 50.44 → 42.04 Hz, reference 41.03 Hz; about 25 s), `random_vibration_cantilever` on 1.6 mm instead of 4 mm (762.2 → 701.2 Hz, reference 686.1 Hz; about 12 s), `buckling_column` on ten-node tetrahedra of 10 mm (first load factor 4.93 → 4.108, reference 4.087) and `topology_cantilever3d` on 0.1 m with at most 60 updates (the layout's compliance on ten-node tetrahedra 1,570 → 1,391 J; about 30 s). `harmonic_plate`, `transient_plate` and `vibroacoustic_plate_cavity` cannot reach 5 % with linear tetrahedra inside the size bound; their names and pages now state how far off they are.

## 한국어

- `simcase`: **함께 싣는 3D 구조 예제의 메시가 굽힘에서 17–34 % 너무 뻣뻣하지 않게 했고, 고치지 못한 예제는 그렇다고 밝힙니다.** 선형 사면체는 굽힘에서 잠기고, 사용자는 예제의 메시를 베껴 씁니다. `response_spectrum_cantilever`는 25 mm 대신 7.3 mm(첫 진동수 50.44 → 42.04 Hz, 기준 41.03 Hz, 약 25초), `random_vibration_cantilever`는 4 mm 대신 1.6 mm(762.2 → 701.2 Hz, 기준 686.1 Hz, 약 12초), `buckling_column`은 10 mm의 10절점 사면체(첫 하중 배수 4.93 → 4.108, 기준 4.087), `topology_cantilever3d`는 0.1 m와 갱신 최대 60번(배치의 10절점 사면체 순응도 1,570 → 1,391 J, 약 30초)입니다. `harmonic_plate`, `transient_plate`, `vibroacoustic_plate_cavity`는 크기 상한 안에서 선형 사면체로 5 %에 이르지 못하므로, 이름과 문서에 얼마나 벗어나는지 적었습니다.
