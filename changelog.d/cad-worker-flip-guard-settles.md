# Fixed

## English

- CAD worker: **sampling a model for meshing no longer makes a Lawson flip whose new side refine would split again.** Such a flip only handed refine work whose new samples opened the next flip, one step per round, so a large curved face could keep changing past the sampling's eight rounds. NIST CTC-05 at h 2 mm (X3b) was refused as CAD_MESH_UNSUPPORTED surface for this reason (12 triangles per round on each of two 38,569 mm² cylinders); it is now sampled in about 12 s, every curved face in the PLC's curved list, smallest PLC angle 3.09°. The eight-round limit is unchanged. Over the 517 recorded mesh requests, 16 give a different PLC (MQ5, MQ7, MQ8, T5, EL5, EL6, EL7, RF3, LM4 and X3 at h 8, 10 and 12), all still meshed, with fewer triangles on the changed faces; MQ7's smallest V / h_loc^3 falls from 7.2e-4 to 1.2e-4 and its deviation rises from 0.078 to 0.097 mm, and X3's at h 10 from 9.6e-7 to 7.4e-7 (X3's K2 floor is not applied).

## 한국어

- CAD 작업기: **메시용 표본에서, 새 변을 refine이 다시 나눌 Lawson flip은 더 하지 않습니다.** 그런 flip은 refine에 일을 넘기고, 그 새 표본점이 다음 flip을 여는 일을 라운드마다 한 걸음씩 되풀이해, 큰 곡면이 표본의 8라운드를 넘도록 계속 바뀔 수 있었습니다. NIST CTC-05의 h 2 mm(X3b)는 이 때문에 CAD_MESH_UNSUPPORTED surface로 거부되었습니다(38,569 mm² 원기둥 둘에서 라운드마다 삼각형 12개씩). 이제는 약 12초에 표본이 끝나고, 모든 곡면이 PLC의 곡면 목록에 있으며, PLC 최소각은 3.09°입니다. 8라운드 한도는 그대로입니다. 기록된 메시 요청 517개 중 16개의 PLC가 달라지며(MQ5, MQ7, MQ8, T5, EL5, EL6, EL7, RF3, LM4와 h 8, 10, 12의 X3), 모두 그대로 메시되고 바뀐 면의 삼각형은 줄어듭니다. MQ7의 최소 V / h_loc^3은 7.2e-4에서 1.2e-4로 내려가고 편차는 0.078에서 0.097 mm로 오르며, h 10의 X3은 9.6e-7에서 7.4e-7로 내려갑니다(X3에는 K2 하한을 적용하지 않습니다).
