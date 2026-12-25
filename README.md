# krwdepth-lab

Độ sâu công thức De Morgan `D(f)` và tính cộng tính khi hợp thành — census exact
ở quy mô nhỏ, lấy cảm hứng từ phản ví dụ dạng mạnh của giả thuyết KRW
(Karchmer–Raz–Wigderson).

**English summary.** Exact census of De Morgan formula depth for all Boolean
functions on 2, 3 and 4 variables, exact composition depth `D(f∘g)` for all
2-variable pairs, exact leaf size on 3 variables, and ablations (monotone
leaves, NOT gates costing 1, no constant leaves). Headline: at 2 variables
composition is perfectly additive for every pair of nonconstant functions,
including self-composition — the 3/4-ratio phenomenon of the source paper
needs larger functions. Pure standard library; 23 unit tests; benchmark of
10 tables in about 22 seconds.

## Nguồn và phạm vi

- Bài báo: Ari Karchmer, Mauricio Karchmer, *A Counterexample to a Strong
  Form of the KRW Conjecture*, arXiv:2612.41222 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.41222
- Chỉ đọc abstract. Khẳng định của tác giả (chưa tái lập): có họ hàm `F` trên
  `n` biến với `D(F) = 2 log n + O(log log n)` nhưng
  `D(F∘F) = 3 log n + O(log log n)`, tức độ sâu hợp thành chỉ bằng ba phần tư
  tổng hai độ sâu, bác bỏ dạng mạnh `D(f∘g) ≥ D(f)+D(g) − o(D(f)+D(g))`;
  số lá tối thiểu tương ứng `n^{2+o(1)}` và `n^{3+o(1)}`; dựng bằng mã sửa
  lỗi và expansion.
- Lab này **không** tái lập họ `F`, chứng minh hay construction gốc. Lab tính
  exact ở quy mô census được, nơi hành vi cộng tính còn nguyên vẹn, và đo các
  đại lượng liên quan (leaf size, sensitivity, ablation mô hình lá/cổng).

## Quy ước (abstract không cố định, lab tự chốt và ghi rõ)

- Lá: literal `x_i`, `¬x_i` và hai hằng số, đều sâu 0.
- Cổng AND/OR hai đầu vào: sâu `1 + max(sâu hai con)`.
- `D(f)`: độ sâu tối thiểu. `L(f)`: số lá tối thiểu (hằng số tính 1 lá).
- Bảng chân trị là số nguyên: bit `x` là `f(x)`, biến `i` là bit `i` của `x`.
- Mức `levels[d]` = tập mọi bảng chân trị có `D ≤ d`, sinh bằng cặp AND
  (OR suy ra qua phần bù: `a∨b = ¬(¬a∧¬b)`), nên census là exact, không lấy mẫu.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`)

1. **Census độ sâu trọn vẹn n=2,3,4.** Phân phối `D`: n=2 là
   `{0:6, 1:8, 2:2}`; n=3 là `{0:8, 1:24, 2:94, 3:112, 4:18}`; n=4 là
   `{0:10, 1:48, 2:684, 3:17064, 4:47634, 5:96}`. Độ sâu cực đại là
   2, 4, 5 tại n=2,3,4 — hàm điển hình n=4 đã sâu 4 (47.634/65.536).
2. **Hàm cực trị không phải parity là chính.** n=3 có 18 hàm sâu 4: trọng số
   3 và 5 mỗi loại 8 hàm, trọng số 4 chỉ 2 hàm — và đúng 2 hàm affine đó là
   parity cùng phần bù. n=4 có 96 hàm sâu 5, trọng số 7/8/9 là 16/64/16,
   **không hàm nào affine** (parity4 chỉ sâu 4). Cả 96 hàm đều có construction
   sâu 5 dạng "thêm một điểm": `f = (f ∪ {p}) ∧ ¬{p}` với `p ∉ f`, thừa số đầu
   sâu ≤4, thừa số sau là clause sâu 2; trong khi mọi phép tách Shannon theo
   một biến đều kẹt ở max-depth restriction bằng 4 (construction Shannon cho 6).
3. **Hợp thành 2 biến cộng tính hoàn hảo.** Với mọi cặp `f,g` 2 biến không hằng
   (196/196 cặp), `D(f∘g) = D(f)+D(g)` exact; khiếm khuyết (defect) chỉ xuất
   hiện khi một phía là hằng số (32 cặp defect 1, 8 cặp defect 2, đều tầm
   thường). Đặc biệt tự hợp thành: `D(f∘f) = 2D(f)` cho cả 16 hàm — XOR tự hợp
   thành là parity4 sâu 4. Tỉ lệ 3/4 của bài báo không thể xuất hiện ở quy mô
   này; nó cần họ hàm lớn có cấu trúc mã/expansion.
4. **Hợp thành ba lần mới chỉ có khe.** `f∘f∘f` với `f` 2 biến: cận dưới bằng
   restriction về `f∘f` (mọi `f` không hằng đều có restriction thành literal),
   cận trên `3D(f)`; XOR cho parity8 với `4 ≤ D ≤ 6`, AND/OR cho AND8/OR8 sâu
   đúng 3. Census trực tiếp 8 biến nằm ngoài tầm bảng chân trị mức.
5. **Leaf size có dải cấm.** n=3: `L` phân phối
   `{1:8, 2:24, 3:64, 4:30, 5:80, 6:32, 8:16, 10:2}` — không hàm nào có
   `L = 7` hay `L = 9`; cặp `(D,L)` chỉ nằm trên các dải
   `(2,3),(2,4),(3,5),(3,6),(4,8),(4,10)`. Cực đại `L=10` đúng parity3 và phần
   bù (sâu 4, trong khi `2^D = 16`). n=2 thì `L = 2^D` cho mọi hàm.
6. **Ablation mô hình.** (a) Lá đơn điệu (chỉ literal dương): 20 hàm đơn điệu
   3 biến không hàm nào bị phạt sâu so với De Morgan đầy đủ. (b) Cổng NOT tính
   giá 1 (lá chỉ literal dương): 169/256 hàm bị phạt đúng 1, 87 hàm không phạt,
   không hàm nào phạt quá 1 — đẩy phủ định xuống lá tiết kiệm tối đa một tầng
   ở n=3. (c) Bỏ lá hằng số: chỉ hai hàm hằng đổi sâu (0→1), còn lại nguyên vẹn.
7. **Sensitivity không quyết định độ sâu.** n=3: sensitivity 3 gồm cả sâu
   2 (16 hàm), 3 (104 hàm) và 4 (18 hàm); mọi hàm cực trị đều có sensitivity 3
   nhưng chiều ngược lại sai xa.
8. **Họ có cấu trúc.** AND/OR sâu `⌈log2 n⌉` (kiểm n=3,4,5: 2,2,3; cận dưới vì
   công thức sâu `d` có tối đa `2^d` lá mà mỗi biến phải xuất hiện), nên
   AND tự hợp thành cộng tính exact ở lũy thừa của 2. Parity sâu 4 tại cả n=3
   lẫn n=4, majority/threshold-2 sâu 3 tại n=3,4; cả ba họ đều sâu ≥4 tại n=5
   (không nằm trong mức sâu ≤3, mức này chỉ chứa 695.496 trong `2^32` hàm
   5 biến). Mux IND_1 sâu 2.
9. **Hợp thành hỗn hợp 5 biến.** `f(g,h)` với `f,g` 2 biến, `h` 3 biến
   (65.536 trường hợp): 51.984 trường hợp có `D ≤ 3` exact; trong các trường
   hợp thiết yếu (f phụ thuộc cả hai biến, g,h không hằng) mà exact được,
   defect so với cận trên thay thế chỉ là 0 (13.584) hoặc 1 (9.216) — defect
   lớn chỉ đến từ tọa độ bị bỏ qua/hằng số. 13.552 trường hợp còn lại có
   `D ≥ 4`, trong đó 576 trường hợp cận trên thay thế bằng 6.
10. **Tự hợp thành 3 biến: khe còn rộng.** Mọi `f` 3 biến không hằng đều có
    restriction thành literal nên `D(f) ≤ D(f∘f) ≤ 2D(f)`; với 18 hàm cực trị
    sâu 4 khe là `4 ≤ D(f∘f) ≤ 8` và leaf size cận trên `L(f)^2 ≤ 100`.
    Cận đếm thô (số công thức sâu ≤d) cho thấy tồn tại hàm sâu >1, >5, >12,
    >28 tại n=4, 8, 16, 32 — độ sâu điển hình tăng tuyến tính theo `2^n`
    trong thang log, xa hẳn họ `2 log n` của bài báo.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench             # 10 bảng, khoảng 22 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Giới hạn và hướng tiếp

- Chưa đọc toàn văn: họ `F`, mã/expansion và chứng minh cận dưới gốc chưa đối
  chiếu; quy ước lá hằng số sâu 0 là của lab.
- Census mức dừng ở n=4 (mức sâu ≤3 tại n=5, ≤4 tại n=4 là phần nặng nhất);
  `D(f∘f)` cho `f` 3 biến và `D(parity8)` cần solver tổng hợp công thức
  (SAT/backtracking phá đối xứng) thay vì liệt kê mức.
- Hướng v0.2: đọc toàn văn đối chiếu construction; tổng hợp công thức sâu
  `d` cho parity8/majority5 bằng tìm kiếm có phá đối xứng; leaf size exact cho
  hàm 4 biến chọn lọc (parity4, hàm cực trị sâu 5); họ addressing IND_m hợp
  thành và cận dưới kiểu Karchmer–Wigderson (hình chữ nhật) tính exact quy mô nhỏ.

## Giấy phép

MIT — xem `LICENSE`.
