# decoembed-lab

Lab exact (Fraction, thư viện chuẩn thuần) về ba mảnh kiểm chứng được của
ý tưởng **phân rã QUBO đồng thời với minor-embedding**: chia bài toán
`E(x) = sum_i h_i x_i + sum_{i<j} J_ij x_i x_j` (`x_i ∈ {0,1}`) thành các
khối giữ lại càng nhiều *khối lượng hệ số* (`|h_i|`, `|J_ij|`) bên trong
khối càng tốt; xử lý các tương tác bị cắt bằng dạng *centered* thay vì bỏ
hẳn; và nhúng đồ thị logic của một khối vào đồ thị phần cứng bằng các
chuỗi qubit liên thông rời nhau. Mọi con số dưới đây là exact — census
liệt kê toàn bộ, không lấy mẫu.

> **English summary.** Exact-arithmetic toy inspired only by the abstract
> of arXiv:2612.40045 (Decoembedder). Replacing a cut term `J x_i x_j` by
> the centered `J (x_i + x_j)/2` changes the per-edge error from
> `{0,0,0,J}` to `{0,-J/2,-J/2,0}`: same mean absolute error, half the
> range, a third of the variance — so the a-priori warm-start gap bound
> (cut mass) halves for free. In a full census of 5184 sign/field
> instances at n=4, centered cuts mean gap 0.670 -> 0.447 (2+2 blocks)
> and 1.004 -> 0.337 (singletons), yet it is strictly *worse* than
> dropping in 701/5184 and 416/5184 instances respectively. Greedy
> mass-retaining block growth is optimal from every seed on a clustered
> instance but falls into a dead-end trap (19 vs optimal 27) when a
> strong edge leads nowhere. Exact minor-embedding search: K3 cannot
> embed in a 9-qubit path or star at all, needs all 9 qubits of a
> 9-cycle, but only 4 qubits of a 3x3 grid; K4 needs the whole 3x3 grid,
> and K5 does not embed in a 4x4 grid with chains of length <= 3.
> One round of exact block-coordinate refinement after the warm start
> cuts mean gap 0.529 -> 0.110 over all 32768 sign patterns at n=6.
> Standard library only.

## Nguồn cảm hứng và giới hạn

Chỉ đọc abstract của arXiv:2612.40045, "Decoembedder: Simultaneous QUBO
Decomposition and Minor-Embedding for Quantum Annealers" (Gómez-Tejedor,
Pinilla, Osaba, Villar-Rodriguez, Gorria-Corres; nộp 23/12/2026): kết nối
hạn chế của quantum annealer giới hạn kích thước QUBO nhúng trực tiếp
được; Decoembedder phân rã và minor-embed đồng thời để tạo warm start cho
instance lớn hơn, kết hợp chiến lược chọn biến giữ khối lượng hệ số trong
khối với thủ tục nhúng tăng dần thích ứng kích thước khối theo kết nối
phần cứng; chặn trên cho khoảng tối ưu kỳ vọng tách lỗi giải bài toán con
khỏi lỗi phân rã; một dạng centered giảm một nửa đóng góp của tương tác
bị cắt vào chặn lỗi mà không cần thêm yêu cầu nhúng; thí nghiệm trên 150
instance QUBO với D-Wave Advantage2 cho khối con lớn hơn, giữ tỉ lệ khối
lượng hệ số cao hơn và warm start năng lượng thấp hơn phương pháp phân rã
cơ sở.

Lab này **không** tái lập thuật toán, phần cứng hay số đo của bài gốc.
Nó tự hình thức hoá phần kiểm chứng được toàn bộ bằng số học exact:
sai số từng cạnh cắt và chặn khoảng tối ưu, census gap warm start trên
toàn bộ mẫu dấu/trường nhỏ, chọn khối greedy theo khối lượng giữ lại so
với tối ưu liệt kê, và tìm minor-embedding exact bằng backtracking trên
phần cứng đồ chơi (path/cycle/star/grid/complete). Census mẫu dấu dùng
số nguyên bitmask (mục tiêu centered nhân đôi để giữ nguyên), phần còn
lại dùng `Fraction`; cả hai đều exact.

## Phát hiện chính (benchmark 12 bảng, ~14,5 giây; 18 test)

1. **Centered giảm nửa khoảng sai số, không giảm sai số tuyệt đối trung
   bình**: một cạnh cắt `J=2` có sai số drop `(0,0,0,2)`, centered
   `(0,-1,-1,0)` — khoảng 2 -> 1, phương sai 3/4 -> 1/4, nhưng
   `mean|e| = 1/2` ở cả hai. Tổng quát sai số centered của một cạnh là
   `-J/2` khi hai đầu khác nhau, 0 khi bằng nhau.
2. **Chặn gap giảm một nửa miễn phí**: gap warm start `<=` khoảng sai
   số `<=` khối lượng cắt (drop) hay một nửa của nó (centered). Census
   dấu n=4, chia 2+2: khoảng sai số exact của drop là 2/3/4 với tần suất
   8/32/24 (chặn 4), centered là 1/2 với 32/32 (chặn 2).
3. **Census gap n=4 (5184 instance, h ∈ {-1,0,1}, J ∈ {-1,1})**: chia
   2+2, gap trung bình drop 3475/5184 ≈ 0,670 -> centered 193/432 ≈
   0,447, tối ưu 2715 -> 3025 instance; chia 1+3: 0,485 -> 0,128; toàn
   singleton: 1,004 -> 0,337, gap tối đa 6 -> 1.
4. **Nhưng centered thua drop ở từng instance không hiếm**: tệ hơn
   nghiêm ngặt trong 701/5184 (2+2), 225/5184 (1+3), 416/5184
   (singleton). Ví dụ sạch: J đều = 2, h = -2, chia 4+4 — drop đạt tối
   ưu (gap 0), centered trả về toàn 0 (gap 2) vì giá cắt centered đẩy
   mọi biến xuống dưới ngưỡng bật.
5. **Greedy giữ khối lượng: hoàn hảo trên cụm, sập bẫy ngõ cụt**: trên
   instance hai cụm (trong cụm J=4, giữa cụm 1/4), greedy đạt tối ưu từ
   mọi seed với mọi k=2..6. Trên instance bẫy (cạnh 0-1 nặng 10 nhưng 1
   là ngõ cụt; tam giác 2-3-4 cạnh 9), greedy từ seed 0 giữ 19 so với
   tối ưu 27 ở k=3; chỉ 2/5 seed đạt tối ưu.
6. **Chọn phân hoạch quan trọng hơn kích thước khối**: instance cụm
   n=8 (h=-1, trong cụm J=4, giữa cụm -1/4, tối ưu -9/4): phân hoạch
   contiguous/greedy giữ 56/60 khối lượng, gap 0; interleaved giữ 26/60,
   gap drop 21/4, centered 9/4. Toàn singleton: gap drop 153/4 (bật hết
   mọi biến) so với centered 9/4 (tắt hết) — centered cứu được thảm hoạ
   nhưng vẫn không thấy cặp tối ưu.
7. **Khối lượng giữ lại không đơn điệu theo trần kích thước khối**:
   greedy partition với trần 4 giữ 56/60, trần 6 chỉ 42/60 vì khối dư
   (6,7) bị bỏ lại nhỏ; trần 3 giữ 57/2.
8. **Phần cứng quyết định khối nào nhúng được, không chỉ kích thước**:
   K3 không nhúng được vào path/star 9 qubit ở bất kỳ ngân sách nào,
   cần trọn 9 qubit của cycle 9 (ba cung phải phủ kín vòng mới kề nhau
   từng đôi), nhưng chỉ 4 qubit trên lưới 3x3. K4 cần trọn lưới 3x3
   (9 qubit); K5 không nhúng được vào lưới 3x3, và trên lưới 4x4 với
   chuỗi dài <= 3 cũng không (K4 cần chuỗi dài 3, 9 qubit).
9. **Đồ thị thưa cũng bị phần cứng chặn**: C5 không nhúng vào path 8,
   cần 8 qubit trên cycle 8 nhưng chỉ 6 trên lưới 3x3; sao 6 đỉnh cần
   7 qubit trên lưới 3x3 (tâm phải dài chuỗi) so với 6 trên star.
10. **Tinh chỉnh sau warm start rẻ và hiệu quả**: census 32768 mẫu dấu
    n=6 chia 3+3 — warm start centered gap trung bình 17347/32768 ≈
    0,529, tối ưu 20994/32768; một vòng block-coordinate descent exact
    (giải lại từng khối với khối kia cố định) xuống 0,110 và tối ưu
    29935/32768; ba vòng 0,090; lật từng bit tham lam chỉ 0,213.

## Cách chạy

```bash
python3 -m unittest discover -s tests -v   # 18 test, ~33 giây (chứng minh không-nhúng được là phần chậm)
python3 benchmarks/bench.py                # 12 bảng, ~14,5 giây
```

API chính trong `decoembed_lab`: `energy`, `total_mass` /
`retained_mass` / `cut_mass`, `approx_energy` / `approx_error` /
`error_range` / `gap_bound` (mode `"drop"` / `"centered"`),
`solve_exact`, `warm_start` / `warm_gap`, `greedy_block` /
`optimal_block` / `greedy_partition`, `hardware_graph`, `can_embed` /
`min_qubits` / `embedding_valid`, `block_coordinate_refine` /
`local_flip_refine`.

## Hướng mở (v0.2)

Đọc toàn văn để đối chiếu chiến lược chọn biến và dạng centered gốc;
nhúng tăng dần kiểu "mở rộng khối khi còn nhúng được" thay vì trần kích
thước cố định; phần cứng Pegasus/Zephyr đồ chơi; chuỗi đứt (chain break)
với cường độ chuỗi hữu hạn và ngưỡng exact; khối dư giải cổ điển kiểu
residual; census n=8 mẫu dấu thưa cho gap và độ chặt của chặn.
