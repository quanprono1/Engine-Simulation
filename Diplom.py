import streamlit as st
import math

st.set_page_config(page_title="Термогазодинамический расчет ТРДД", layout="wide")

# ==========================================
# 2.1 ИСХОДНЫЕ ДАННЫЕ (Sidebar)
# ==========================================
st.sidebar.header("2.1 Исходные данные")

st.sidebar.subheader("Параметры полета и воздуха")
H = st.sidebar.number_input("Высота H (м)", value=0)
M_p = st.sidebar.number_input("Число Маха (M_п)", value=0.0)
G_B_sum = st.sidebar.number_input("Суммарный расход (G_ВΣ, кг/с)", value=490.0)
m_bypass = st.sidebar.number_input("Степень двухконтурности (m)", value=8.5)
T_g_star = st.sidebar.number_input("Температура газа (T_г*, К)", value=2000.0)

st.sidebar.subheader("Степени повышения давления")
pi_B = st.sidebar.number_input("Вентилятор (π_В*)", value=1.6)
pi_KND = st.sidebar.number_input("Контур КНД (π_КНД*)", value=2.4)
pi_KVD = st.sidebar.number_input("КВД (π_КВД*)", value=17.0)

st.sidebar.subheader("КПД компонентов")
eta_B = st.sidebar.number_input("Вентилятор (η_вен*)", value=0.89)
eta_podp = st.sidebar.number_input("Подпорные ступени (η_подп*)", value=0.90)
eta_KVD = st.sidebar.number_input("КВД (η_КВД*)", value=0.91)
eta_TND = st.sidebar.number_input("ТНД (η_ТНД*)", value=0.92)
eta_TVD = st.sidebar.number_input("ТВД (η_ТВД*)", value=0.93)
eta_G = st.sidebar.number_input("ОКС (η_Г)", value=0.99)
eta_m_TK = st.sidebar.number_input("Мех. КПД ТК (η_тТК)", value=0.99)
eta_m_TV = st.sidebar.number_input("Мех. КПД ТВ (η_тТВ)", value=0.995)

st.sidebar.subheader("Коэффициенты потерь и прочее")
sigma_BX = st.sidebar.number_input("Входное устройство (σ_ВХ)", value=0.995)
sigma_KS = st.sidebar.number_input("Камера сгорания (σ_КС)", value=0.95)
sigma_II = st.sidebar.number_input("Наружный контур (σ_II)", value=0.98)
phi_c = st.sidebar.number_input("Скорость сопла (φ_с)", value=0.95)
delta_otb = st.sidebar.number_input("Отбор воздуха (δ_отб)", value=0.12)
K_r = st.sidebar.number_input("Коэфф. неравномерности (K_r)", value=0.88)
L_0 = st.sidebar.number_input("Стехиометрический коэфф. (L_0)", value=14.9)

# ==========================================
# ЯДРО РАСЧЕТА (Lõi tính toán)
# ==========================================
# Константы
k_B = 1.4; R_B = 287.3
k_G = 1.33; R_G = 289
c_p_B = 1005; c_p_G = 1165
H_u = 42900000

# --- Атмосфера ---
if H <= 11000:
    T_H = 288.15 - 0.0065 * H
    P_H = 101325 * math.pow(1 - 0.0065 * H / 288.15, 5.25588)
else:
    T_H = 216.65
    P_H = 22632 * math.exp(-0.00015766 * (H - 11000))
a_H = math.sqrt(k_B * R_B * T_H)
V_p = M_p * a_H

# --- 2.2 КНД ---
pi_lambda_p = 1.0 # Для M_п = 0
P_B_star = P_H * sigma_BX / pi_lambda_p
T_B_star = T_H 

P_VN_star = P_B_star * pi_B
L_B = (k_B/(k_B-1)) * R_B * T_B_star * (math.pow(pi_B, (k_B-1)/k_B) - 1) / eta_B
T_VN_star = T_B_star + L_B / ( (k_B/(k_B-1)) * R_B )

pi_podp = (pi_KND / pi_B) / K_r
P_podp_in_star = P_VN_star * K_r
T_podp_in_star = T_VN_star
L_podp = (k_B/(k_B-1)) * R_B * T_podp_in_star * (math.pow(pi_podp, (k_B-1)/k_B) - 1) / eta_podp
P_podp_star = P_podp_in_star * pi_podp
T_podp_star = T_podp_in_star + L_podp / ( (k_B/(k_B-1)) * R_B )

# --- 2.3 КВД ---
L_KVD = (k_B/(k_B-1)) * R_B * T_podp_star * (math.pow(pi_KVD, (k_B-1)/k_B) - 1) / eta_KVD
P_K_star = P_podp_star * pi_KVD
T_K_star = T_podp_star + L_KVD / ( (k_B/(k_B-1)) * R_B )

# --- 2.4 ОКС ---
cpn_T_g = c_p_G * T_g_star
cpn_T_0 = 1.165 * 293 * 1000 
cp_T_k = c_p_B * T_K_star
q_t = (cpn_T_g - cp_T_k) / (H_u * eta_G - cpn_T_g + cpn_T_0)

P_G_star = P_K_star * sigma_KS
G_BI = G_B_sum / (1 + m_bypass)
alpha_KS = 1 / (L_0 * q_t)
G_B_KS = G_BI * (1 - delta_otb)
G_T = G_B_KS * q_t

# --- 2.5 ТВД ---
X_TK = L_KVD / (c_p_G * T_g_star * eta_TVD * (1 + q_t) * (1 - delta_otb) * eta_m_TK)
pi_TK_star = math.pow(1 - X_TK, -k_G/(k_G-1))
P_TK_star = P_G_star / pi_TK_star
T_TK_star = T_g_star * (1 - X_TK * eta_TVD)

# --- 2.6 ТНД ---
X_TV = ((1 + m_bypass) * L_B + L_podp) / (c_p_G * T_TK_star * eta_TND * (1 + q_t) * (1 - delta_otb) * eta_m_TV)
pi_TV_star = math.pow(1 - X_TV, -k_G/(k_G-1))
P_T_star = P_TK_star / pi_TV_star
T_T_star = T_TK_star * (1 - X_TV * eta_TND)

# --- 2.7 СОПЛА ---
# Внутренний контур (I)
pi_lambda_cIs = P_H / P_T_star
lambda_cIs = math.sqrt(((k_G+1)/(k_G-1)) * (1 - math.pow(pi_lambda_cIs, (k_G-1)/k_G))) if pi_lambda_cIs < 1 else 0
lambda_cI = lambda_cIs * phi_c
P_cI_star = P_H / math.pow(1 - (k_G-1)/(k_G+1)*lambda_cI**2, k_G/(k_G-1))
C_cI = 18.1 * lambda_cI * math.sqrt(T_T_star)
P_ud_I = (1 + q_t * (1 - delta_otb)) * C_cI - V_p

# Наружный контур (II)
P_II_star = P_VN_star * sigma_II
T_II_star = T_VN_star
pi_lambda_cIIs = P_H / P_II_star
lambda_cIIs = math.sqrt(((k_B+1)/(k_B-1)) * (1 - math.pow(pi_lambda_cIIs, (k_B-1)/k_B))) if pi_lambda_cIIs < 1 else 0
lambda_cII = lambda_cIIs * phi_c
P_cII_star = P_H / math.pow(1 - (k_B-1)/(k_B+1)*lambda_cII**2, k_B/(k_B-1))
C_cII = 18.3 * lambda_cII * math.sqrt(T_II_star)
P_ud_II = C_cII - V_p

# --- 2.8 УДЕЛЬНЫЕ ПАРАМЕТРЫ ---
P_ud_sum = (P_ud_I + m_bypass * P_ud_II) / (1 + m_bypass)
P_thrust = P_ud_sum * G_B_sum
C_ud = 3600 * (q_t * (1 - delta_otb)) / (P_ud_sum * (1 + m_bypass))


# ==========================================
# ОТОБРАЖЕНИЕ РЕЗУЛЬТАТОВ (Giao diện hiển thị)
# ==========================================
st.title("✈️ Термогазодинамический расчет ТРДД")
st.markdown("---")

st.header("2.2 Компрессор низкого давления (КНД)")
c1, c2, c3 = st.columns(3)
c1.metric("Вентилятор: P_вн*", f"{P_VN_star:.1f} Па")
c2.metric("Вентилятор: T_вн*", f"{T_VN_star:.2f} К")
c3.metric("Работа вентилятора: L_B", f"{L_B:.1f} Дж/кг")

c4, c5, c6 = st.columns(3)
c4.metric("Подпорные ступени: P_подп*", f"{P_podp_star:.1f} Па")
c5.metric("Подпорные ступени: T_подп*", f"{T_podp_star:.2f} К")
c6.metric("Работа подпор. ступеней: L_подп", f"{L_podp:.1f} Дж/кг")

st.markdown("---")
st.header("2.3 Компрессор высокого давления (КВД)")
c7, c8, c9 = st.columns(3)
c7.metric("Давление за КВД: P_к*", f"{P_K_star:.1f} Па")
c8.metric("Температура за КВД: T_к*", f"{T_K_star:.2f} К")
c9.metric("Работа КВД: L_КВД", f"{L_KVD:.1f} Дж/кг")

st.markdown("---")
st.header("2.4 Основная камера сгорания (ОКС)")
c10, c11, c12 = st.columns(3)
c10.metric("Отн. расход топлива: q_т", f"{q_t:.5f}")
c11.metric("Давление за ОКС: P_г*", f"{P_G_star:.1f} Па")
c12.metric("Расход воздуха через ОКС: G_ВКС", f"{G_B_KS:.2f} кг/с")

st.markdown("---")
st.header("2.5 Турбина высокого давления (ТВД)")
c13, c14, c15 = st.columns(3)
c13.metric("Параметр: X_ТК", f"{X_TK:.4f}")
c14.metric("Давление за ТВД: P_тк*", f"{P_TK_star:.1f} Па")
c15.metric("Температура за ТВД: T_тк*", f"{T_TK_star:.2f} К")

st.markdown("---")
st.header("2.6 Турбина низкого давления (ТНД)")
c16, c17, c18 = st.columns(3)
c16.metric("Параметр: X_ТВ", f"{X_TV:.4f}")
c17.metric("Давление за ТНД: P_т*", f"{P_T_star:.1f} Па")
c18.metric("Температура за ТНД: T_т*", f"{T_T_star:.2f} К")

st.markdown("---")
st.header("2.7 Расчет параметров раздельных реактивных сопел")
st.subheader("Внутренний контур (I)")
c19, c20, c21 = st.columns(3)
c19.metric("Приведенная скорость: λ_cI", f"{lambda_cI:.4f}")
c20.metric("Скорость истечения: C_cI", f"{C_cI:.1f} м/с")
c21.metric("Удельная тяга: P_удI", f"{P_ud_I:.1f} Н·с/кг")

st.subheader("Наружный контур (II)")
c22, c23, c24 = st.columns(3)
c22.metric("Приведенная скорость: λ_cII", f"{lambda_cII:.4f}")
c23.metric("Скорость истечения: C_cII", f"{C_cII:.1f} м/с")
c24.metric("Удельная тяга: P_удII", f"{P_ud_II:.1f} Н·с/кг")

st.markdown("---")
st.header("2.8 Удельные параметры двигателя")
c25, c26, c27 = st.columns(3)
c25.metric("Общая удельная тяга: P_уд", f"{P_ud_sum:.2f} Н·с/кг")
c26.metric("Тяга двигателя: P", f"{P_thrust:.1f} Н")
c27.metric("Удельный расход топлива: C_уд", f"{C_ud:.5f} кг/(Н·ч)")
# ==========================================
# MODULE MỞ RỘNG: VẼ ĐỒ THỊ NGHIÊN CỨU
# ==========================================
import numpy as np
import matplotlib.pyplot as plt

st.markdown("---")
st.header("Графики исследования ")
st.markdown("*(Этот модуль автоматически повторяет расчет 30 раз для построения характеристической кривой.)*")

# 1. Đóng gói toán học thành hàm nhỏ để chạy vòng lặp
def calc_for_plot(T_g, m, pi_KVD, M_p, H):
    # Khí quyển
    T_H_plot = 288.15 - 0.0065 * H if H <= 11000 else 216.65
    P_H_plot = 101325 * math.pow(1 - 0.0065 * H / 288.15, 5.25588) if H <= 11000 else 22632 * math.exp(-0.00015766 * (H - 11000))
    V_p_plot = M_p * math.sqrt(1.4 * 287.3 * T_H_plot)
    P_B_star_plot = P_H_plot * sigma_BX
    
    # Quạt & Tầng tăng áp
    P_VN_star_plot = P_B_star_plot * pi_B
    L_B_plot = (1.4/0.4) * 287.3 * T_H_plot * (math.pow(pi_B, 0.4/1.4) - 1) / eta_B
    T_VN_star_plot = T_H_plot + L_B_plot / ( (1.4/0.4) * 287.3 )
    pi_podp_plot = (pi_KND / pi_B) / K_r
    L_podp_plot = (1.4/0.4) * 287.3 * T_VN_star_plot * (math.pow(pi_podp_plot, 0.4/1.4) - 1) / eta_podp
    T_podp_star_plot = T_VN_star_plot + L_podp_plot / ( (1.4/0.4) * 287.3 )
    
    # KVD
    L_KVD_plot = (1.4/0.4) * 287.3 * T_podp_star_plot * (math.pow(pi_KVD, 0.4/1.4) - 1) / eta_KVD
    T_K_star_plot = T_podp_star_plot + L_KVD_plot / ( (1.4/0.4) * 287.3 )
    
    # Buồng đốt
    q_t_plot = (1165 * T_g - 1005 * T_K_star_plot) / (42900000 * eta_G - 1165 * T_g + 1.165 * 293 * 1000)
    
    # Tuốc bin
    X_TK_plot = L_KVD_plot / (1165 * T_g * eta_TVD * (1 + q_t_plot) * (1 - delta_otb) * eta_m_TK)
    T_TK_star_plot = T_g * (1 - X_TK_plot * eta_TVD)
    
    X_TV_plot = ((1 + m) * L_B_plot + L_podp_plot) / (1165 * T_TK_star_plot * eta_TND * (1 + q_t_plot) * (1 - delta_otb) * eta_m_TV)
    T_T_star_plot = T_TK_star_plot * (1 - X_TV_plot * eta_TND)
    
    # Áp suất
    P_K_star_plot = (P_VN_star_plot * K_r * pi_podp_plot) * pi_KVD
    P_G_star_plot = P_K_star_plot * sigma_KS
    P_TK_star_plot = P_G_star_plot / math.pow(1 - X_TK_plot, -1.33/0.33)
    P_T_star_plot = P_TK_star_plot / math.pow(1 - X_TV_plot, -1.33/0.33)
    
    # Vòi phun
    pi_lambda_cIs_plot = P_H_plot / P_T_star_plot
    lambda_cIs_plot = math.sqrt((2.33/0.33) * (1 - math.pow(pi_lambda_cIs_plot, 0.33/1.33))) if pi_lambda_cIs_plot < 1 else 0
    C_cI_plot = 18.1 * (lambda_cIs_plot * phi_c) * math.sqrt(T_T_star_plot)
    P_ud_I_plot = (1 + q_t_plot * (1 - delta_otb)) * C_cI_plot - V_p_plot
    
    pi_lambda_cIIs_plot = P_H_plot / (P_VN_star_plot * sigma_II)
    lambda_cIIs_plot = math.sqrt((2.4/0.4) * (1 - math.pow(pi_lambda_cIIs_plot, 0.4/1.4))) if pi_lambda_cIIs_plot < 1 else 0
    C_cII_plot = 18.3 * (lambda_cIIs_plot * phi_c) * math.sqrt(T_VN_star_plot)
    P_ud_II_plot = C_cII_plot - V_p_plot
    
    # Kết quả
    P_ud_sum_plot = (P_ud_I_plot + m * P_ud_II_plot) / (1 + m)
    
    # CHỐT CHẶN VẬT LÝ: Tránh chia cho 0 khi lực đẩy quá yếu
    if P_ud_sum_plot <= 0.1:
        C_ud_plot = np.nan # Gán giá trị rỗng để đồ thị không bị vẽ vọt lên
        P_ud_sum_plot = np.nan
    else:
        C_ud_plot = 3600 * (q_t_plot * (1 - delta_otb)) / (P_ud_sum_plot * (1 + m))
    
    return P_ud_sum_plot, C_ud_plot

# 2. Sinh mảng dữ liệu 30 điểm và Vẽ đồ thị
st.subheader("Влияние температуры газа (T_г*) на характеристики двигателя")
# Thay dòng 262 hiện tại bằng dòng này:
T_array = np.linspace(1900, 2200, 30) # Tạo 30 mốc nhiệt độ từ 1900K đến 2200K
P_ud_list = []
C_ud_list = []

for T_val in T_array:
    # Truyền thêm các biến pi_KVD, M_p, H lấy từ các ô nhập liệu của Streamlit ở phía trên vào
    p_val, c_val = calc_for_plot(T_val, m_bypass, pi_KVD, M_p, H)
    P_ud_list.append(p_val)
    C_ud_list.append(c_val)
# Cấu hình hình ảnh đồ thị
fig, ax1 = plt.subplots(figsize=(8, 4))
ax1.set_xlabel('Температура газа перед турбиной T_г* (K)')
ax1.set_ylabel('Удельная тяга P_уд ((Н·с)/кг)', color='tab:blue')
ax1.plot(T_array, P_ud_list, color='tab:blue', linewidth=2)
ax1.tick_params(axis='y', labelcolor='tab:blue')
ax1.grid(True, linestyle='--', alpha=0.5)

# Tạo trục Y thứ 2 cho Tiêu hao nhiên liệu (bên phải)
ax2 = ax1.twinx()
ax2.set_ylabel('Удельный расход топлива C_уд', color='tab:red')
ax2.plot(T_array, C_ud_list, color='tab:red', linewidth=2, linestyle='--')
ax2.tick_params(axis='y', labelcolor='tab:red')

# Xuất đồ thị ra trang Web
st.pyplot(fig)
# ==========================================
# ĐỒ THỊ 2: Ảnh hưởng của pi_KVD
# ==========================================
st.subheader("Влияние степени повышения давления КВД (π_КВД*) на характеристики")
pi_array = np.linspace(10, 35, 30) # Từ 10 đến 35
P_ud_pi = []
C_ud_pi = []

for pi_val in pi_array:
    # Truyền T_g_star và m_bypass hiện tại, thay đổi pi_KVD
    p_val, c_val = calc_for_plot(T_g_star, m_bypass, pi_val, M_p, H) 
    P_ud_pi.append(p_val)
    C_ud_pi.append(c_val)

fig2, ax1_2 = plt.subplots(figsize=(8, 4))
ax1_2.set_xlabel('Степень повышения давления КВД (π_КВД*)')
ax1_2.set_ylabel('Удельная тяга P_уд ((Н·с)/кг)', color='tab:blue')
ax1_2.plot(pi_array, P_ud_pi, color='tab:blue', linewidth=2)
ax1_2.tick_params(axis='y', labelcolor='tab:blue')
ax1_2.grid(True, linestyle='--', alpha=0.5)

ax2_2 = ax1_2.twinx()
ax2_2.set_ylabel('Удельный расход топлива C_уд', color='tab:red')
ax2_2.plot(pi_array, C_ud_pi, color='tab:red', linewidth=2, linestyle='--')
ax2_2.tick_params(axis='y', labelcolor='tab:red')

st.pyplot(fig2)

# ==========================================
# ĐỒ THỊ 3: Ảnh hưởng của hệ số m
# ==========================================
st.subheader("Влияние степени двухконтурности (m) на характеристики")
m_array = np.linspace(2, 10, 30) # Mốc m từ 2 đến 12
P_ud_m = []
C_ud_m = []

for m_val in m_array:
    p_val, c_val = calc_for_plot(T_g_star, m_val, pi_KVD, M_p, H)
    P_ud_m.append(p_val)
    C_ud_m.append(c_val)

fig3, ax1_3 = plt.subplots(figsize=(8, 4))
ax1_3.set_xlabel('Степень двухконтурности (m)')
ax1_3.set_ylabel('Удельная тяга P_уд ((Н·с)/кг)', color='tab:blue')
ax1_3.plot(m_array, P_ud_m, color='tab:blue', linewidth=2)
ax1_3.tick_params(axis='y', labelcolor='tab:blue')
ax1_3.grid(True, linestyle='--', alpha=0.5)

ax2_3 = ax1_3.twinx()
ax2_3.set_ylabel('Удельный расход топлива C_уд', color='tab:red')
ax2_3.plot(m_array, C_ud_m, color='tab:red', linewidth=2, linestyle='--')
ax2_3.tick_params(axis='y', labelcolor='tab:red')

st.pyplot(fig3)

# ==========================================
# ĐỒ THỊ 4: Ảnh hưởng của vận tốc bay (M_p)
# ==========================================
st.subheader("Дроссельная характеристика по скорости (M_п)")
M_array = np.linspace(0.0, 0.85, 30) # Số Mach từ 0 (đứng yên) đến 0.9 (bay hành trình)
P_ud_M = []
C_ud_M = []

for M_val in M_array:
    p_val, c_val = calc_for_plot(T_g_star, m_bypass, pi_KVD, M_val, H)
    P_ud_M.append(p_val)
    C_ud_M.append(c_val)

fig4, ax1_4 = plt.subplots(figsize=(8, 4))
ax1_4.set_xlabel('Число Маха полета (M_п)')
ax1_4.set_ylabel('Удельная тяга P_уд ((Н·с)/кг)', color='tab:blue')
ax1_4.plot(M_array, P_ud_M, color='tab:blue', linewidth=2)
ax1_4.tick_params(axis='y', labelcolor='tab:blue')
ax1_4.grid(True, linestyle='--', alpha=0.5)

ax2_4 = ax1_4.twinx()
ax2_4.set_ylabel('Удельный расход топлива C_уд', color='tab:red')
ax2_4.plot(M_array, C_ud_M, color='tab:red', linewidth=2, linestyle='--')
ax2_4.tick_params(axis='y', labelcolor='tab:red')

st.pyplot(fig4)