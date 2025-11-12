
# mixing_machine_v2.py : implements the mix machine with PyGame, Numpy and Numba !!

# Gerhardt & Schuster - Hodgepodge machine (the mixing machine)

# CopyRight 2019-2022 by Lumachina Software - @_°° Massimiliano Cosmelli (massimiliano.cosmelli@gmail.com)

# Le transizioni di stato dipendono unicamente dallo stato delle celle vicine in quella generazione:
#
# - Qualsiasi cella in salute (stato 0) avrà un nuovo stato che dipende dal numero di cellule vicine infettate A e malate B
#   e da due parametri fissati k1 e k2  (..nuovo stato = [A/k1] + [B/k2]   [] stanno per arrotondamento verso il basso)
# - Qualsiasi cella infetta il suo nuovo stato sarà [S/A] + g con S = somma degli stati adiacenti e g velocità di propagazione dell'infezione
# - Qualsiasi cella infettata non puo' diventare piu' malata di n (n = numero di stati) quindi se è piu' malata di n di prende n
# - Qualsiasi cella malata (cioè nello stato n) diventa sana (cioè nello stato 0) al ciclo successivo

# versione di base

import time
import numpy as np
from random import random,randint,seed
import pygame, sys, traceback
from pygame.locals import *

from numba import jit

from config_mixmachine import *

pygame.init()
screen = pygame.display.set_mode((XRES,YRES))	# the screen
s = pygame.Surface((RES,RES)) 					# the object surface of a dimension of RES x RES
r = s.get_rect()								# the 'pixel' at x,y

def randomize():	seed(time.time())

def terminate(t,ng):
	dt = time.time()-t
	print(f'Velocità :  {ng/dt} generazioni al secondo')			# stampa a console il numero di generazioni
	print(f'Terminato dopo {int(dt)} secondi')
	pygame.quit()
	sys.exit()	

def drawCells(c,rr,gg,bb):
	for x in range(1,DIM[0]-1):
		for y in range(1,DIM[1]-1):							
			s.fill((rr*c[x][y]%256,gg*c[x][y]%256,bb*c[x][y]%256))
			r.x,r.y = x*RES,y*RES	# get an object rectangle from the object surface and place it at position x,y
			screen.blit(s,r)		# link the object rectangle to the object surface
	pygame.display.flip()		# update the entire pygame display

# @jit(nopython=True,nogil=True)		
# def rndCells(q,p):
	#creates an rnd grid
	# return np.random.randint(q,size=(DIM[0]+1,DIM[1]+1))

@jit(nopython=True,nogil=True)
def rndCells(q,p):
	# creates an rnd grid
	c = np.arange((DIM[0]+1)*(DIM[1]+1))
	c = c.reshape((DIM[0]+1,DIM[1]+1))
	c = np.zeros_like(c)
	for i in range(1,DIM[0]-1):
		for j in range(1,DIM[1]-1):	
			if random() < p: c[i][j] = int(random()*q)
	return c
	
@jit(nopython=True,nogil=True)	
def getS(c,i,j):
	# sum of the neighborhoods's status
	return 	c[i-1][j+1]	+ c[i][j+1] + c[i+1][j+1] + \
			c[i-1][j]	+ c[i][j]   + c[i+1][j]	  + \
			c[i-1][j-1]	+ c[i][j-1] + c[i+1][j-1]

@jit(nopython=True,nogil=True)	
def getA(c,i,j,q):
	# sum of the neighborhoods's infected
	return 	(0 < c[i-1][j+1] < q) + \
			(0 < c[i][j+1]   < q) + \
			(0 < c[i+1][j+1] < q) + \
			(0 < c[i-1][j]	 < q) + \
			(0 < c[i+1][j]	 < q) + \
			(0 < c[i-1][j-1] < q) + \
			(0 < c[i][j-1] 	 < q) + \
			(0 < c[i+1][j-1] < q)

@jit(nopython=True,nogil=True)	
def getB(c,i,j,q):
	# sum of the neighborhoods's
	return 	(c[i-1][j+1] == q) + \
			(c[i][j+1]	 == q) + \
			(c[i+1][j+1] == q) + \
			(c[i-1][j]	 == q) + \
			(c[i+1][j]	 == q) + \
			(c[i-1][j-1] == q) + \
			(c[i][j-1]	 == q) + \
			(c[i+1][j-1] == q)

@jit(nopython=True,nogil=True)	
def updateCells(c,cc,q,k1,k2,g):
	# updates the cells status considering the Moore's neighborhoods
	for i in range(1,DIM[0]-1):
		for j in range(1,DIM[1]-1):
			v = c[i][j]
			if v == 0:	
				cc[i][j] = getA(c,i,j,q)//k1 + getB(c,i,j,q)//k2	# si infetta
			elif 0 < v < q:
				try:
					cc[i][j] = getS(c,i,j)//getA(c,i,j,q) + g		# si infetta ancor di piu'
					if cc[i][j] > q: 
						cc[i][j] = q						# ..ma non puo' esser piu' malata di Q
				except:
					cc[i][j] = 0
			else: cc[i][j] = 0										# guarisce (caso c == Q)
	return cc


def main(a):

	# eg.:    py mixing_machine_v2.py .6 256 1 19 1 3 5 2
	try:
		PERC,Q,K1,K2,G,RED,GREEN,BLUE = float(a[0]),int(a[1]),int(a[2]),int(a[3]),int(a[4]),int(a[5]),int(a[6]),int(a[7])
	except:
		RED,GREEN,BLUE = 3,4,1						# rgb components
		Q,K1,K2,G = 256,3,2,5		 				# Q sono il numero di stati e k1,k2,g sono altri parametri
		PERC = 0.6									# percentuale di cellule inizialmente contagiate
	finally:
		print(f'Mixing Machine Parameters %:{PERC} Q:{Q} K1:{K1} K2:{K2} G:{G} RED,GREEN,BLUE:{RED},{GREEN},{BLUE}')
	
	randomize()
	
	CELLS = rndCells(Q,PERC)
	
	NG,T = 0,time.time()
		
	while True:
	
		for event in pygame.event.get():
			if event.type == QUIT:
				terminate(T,NG)
			elif event.type == KEYDOWN:
				if event.key == K_ESCAPE: 
					terminate(T,NG)
				
		drawCells(CELLS,RED,GREEN,BLUE)
		
		NG += 1
		CELLS = updateCells(CELLS,np.copy(CELLS),Q,K1,K2,G)
		pygame.display.set_caption(f'Mix Machine v.1 (c)2022 by Lumachina Software - @_°°           GEN:{NG}')
		
	terminate(T,NG)
			
main(sys.argv[1:])
