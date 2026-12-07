# Vẽ lại Hình S6 từ mô hình Simscape của nhóm

Hình S6 so sánh **mô hình Simscape Multibody** với **mô hình tọa độ** (coordinate-based) trong cùng một phép thử (vận tốc biến thiên hình sin quanh 5 m/s). Hai mô hình này là file gốc của nhóm, không nằm trong gói `NNFPID_Simulink_R2024a`. Vì vậy hình phải được vẽ từ dữ liệu do chính hai mô hình đó xuất ra.

## Bước 1: ghi tín hiệu từ hai mô hình

Trong mỗi mô hình, bật ghi tín hiệu (Signal Logging, hoặc khối To Workspace) cho vận tốc dọc, lực ma sát và mô-men. Nếu có, ghi thêm tốc độ quay thân xe. Đặt tên tín hiệu là `v`, `F`, `T`, `r`.

## Bước 2: lưu dữ liệu

```matlab
outA = sim('TEN_MO_HINH_SIMSCAPE');          % thay bằng tên file của nhóm
outB = sim('TEN_MO_HINH_TOA_DO');
gA = @(o,n) o.logsout.getElement(n).Values;  % lấy timeseries theo tên
vA = gA(outA,'v'); FA = gA(outA,'F'); TA = gA(outA,'T');
vB = gA(outB,'v'); FB = gA(outB,'F'); TB = gA(outB,'T');
tA = vA.Time; tB = vB.Time;
vA = vA.Data; FA = FA.Data; TA = TA.Data;
vB = vB.Data; FB = FB.Data; TB = TB.Data;
save S6_data.mat tA vA FA TA tB vB FB TB     % thêm rA rB nếu có tốc độ quay
```

Lưu ý: `F.Data`, `T.Data` phải cùng thời điểm với `v.Time`. Nếu hai mô hình dùng bước thời gian khác nhau, script sẽ tự nội suy.

## Bước 3: vẽ hình và tính sai lệch

```matlab
E = make_figS6('S6_data.mat');               % tạo figS6.pdf (vector) và figS6.png (600 dpi)
```

Hình gồm 3 ô xếp dọc, chung trục thời gian, rộng 8,9 cm (một cột). Giới hạn trục lấy đúng từ dữ liệu, có đơn vị, chú thích hai đường.

Script in ra sai lệch RMS tương đối, tính bằng 100·rms(B − A)/rms(A), trong đó A là Simscape và B là mô hình tọa độ.

## Bước 4: cập nhật bài báo

- Nếu sai lệch vận tốc và tốc độ quay khác 3,2 % / 4,5 %, sửa câu ở Mục 2.3 (`sec_method.tex`) theo số mới.
- Đưa lại hình vào `supplementary.tex` làm Hình S6.
- Thêm "(Fig. S6)" sau câu đó trong Mục 2.3.
- Nếu bài chỉ còn số liệu vận tốc (không có tốc độ quay), sửa câu cho đúng với những gì hình thể hiện.
