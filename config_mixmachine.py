
# config_mixmachine.py : default configuration file for mix machine

# sample parameters :
#                          PERC  Q  K1 K2 G   RED GREEN BLUE
# ex. py mixing_machine_v1 .6   100 2  3  15  5   3     4
#     py mixing_machine_v1 .6   256 9  1  1   3   4     1
#     py mixing_machine_v1 .6   256 2  1  1   3   4     1
#     py mixing_machine_v1 .6   256 2  1  12  3   4     1
#     py mixing_machine_v1 .6   256 2  1  25  3   4     1
#     py mixing_machine_v1 .7   256 1  25 175 3   4     1
#     py mixing_machine_v1 .6   256 1  19 1   3   5     2

NG = 0											# number of generations

TICKS = 10										# clock ticks	

MAXTIME = 100									# tempo massimo di esecuzione in sec

XRES,YRES,RES = 540,480,4						# screen resolution and dot dimension

DIM = (XRES//RES,YRES//RES)						# dimensione delle matrici di calcolo

RED,GREEN,BLUE = 3,4,1							# rgb components

Q,K1,K2,G = 256,2,3,2			 				# Q sono il numero di stati e k1,k2,g sono altri parametri

PERC = 0.6										# percentuale di cellule inizialmente contagiate
