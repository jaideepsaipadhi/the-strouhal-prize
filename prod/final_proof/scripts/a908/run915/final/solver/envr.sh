# environment of rigc.py for the real approximate solutions
W=/tmp/w913;Y=/tmp/w914;X=/tmp/w915
export MESH=${MESH_:-$X/rkM5.npy} WAKE=$Y/ws27.npz FILES=$X/y_wake0.npz,$Y/y6f.npz,$Y/i_b4.npz,$Y/i_f5.npz,$Y/d4.npz,$Y/e4.npz,$Y/t4.npz,$Y/u4.npz,$Y/c3.npz,$Y/g1.npz ENDS=0:203632468321.5,1:2600,2:1100,3:700,4:470,5:355,6:275,7:235,8:200,9:160,10:140,11:125,12:115,13:105,14:95,15:92,16:85,17:78 OPENBLAS_NUM_THREADS=1 PYTHONWARNINGS=ignore OMP_NUM_THREADS=${T:-1}
export CERT=${CERT:-$X/xA1.npz,$X/xF1.npz,$X/xD1.npz,$X/xE1.npz} MODES=$X/mA.npz,$X/mF.npz TCACHE=$X/tanS CRM=3e9 CBE=3 R0C=203632468321.5 M=10
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
