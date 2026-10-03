# 292 item 1b: sup_U|w_R| <= C_U(300)*c_N*A1^2 (277, rho=1) vs the R0=300 room 0.2-osl = 0.0633
C=0.0801; room=0.2-1.608232*1.47/299**0.5
print('room(dbar 0.2, R0 300, D 1.47) %.4f ; C_g<=10 full room 0.0911'%room)
for cN in (0.023,0.15,0.97,7.47):
  print('c_N %5.3f: w_R share at A1 0.86 %.4f, 1.63 %.4f ; A1_max(room) %.3f'%(cN,C*cN*.86**2,C*cN*1.63**2,(room/(C*cN))**.5))
