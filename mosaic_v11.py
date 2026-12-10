#!/usr/bin/env python

from astropy.io import fits
import matplotlib.pyplot as plt
import numpy as np
import argparse


# between v1-v5, experiemented with differnet ways to calculate the overscan - row-by-row or adopt a 
# constant value, the median, for the whole region. 
# v6. Set overscan to the correct value of 32, but do not use the 1st 2 columns of it or the top/bottom row
# and use median, and trim 32 columns
# v9. 32 columns of overscan. Do not use the 1st 2 columns of it or 8 rows at the top when 
#        computing overscan.
#        Trim the 50 columns of prescan
# v11    Allow for binning in x. Divide Ncols overscan and prescan by binx.


def imdisp(data):

     plt.imshow(data,vmin=np.median(data)-np.std(data),vmax=np.median(data)+np.std(data),origin='lower')

def mosaic(infile):

     # filename of new image to be created
     newimage = infile[:infile.find(".fits")] + "_mos_v" + versNum + ".fits" 

     hdul =  fits.open(infile)
     phead = hdul[0].header
     binx = phead["CCDXBIN"]
     biny = phead["CCDYBIN"]
     q1 = hdul[1].data
     q2 = hdul[2].data
     q3 = hdul[3].data
     q4 = hdul[4].data
     
     (ny,nx) = q1.shape
     ncovrscn = 32//binx
     xtrim = nx - ncovrscn

     # subtracting the median within the 'restricted' overscan region and trimming
     # ncovrscn of overscan
     # ncrej = reject ncrej first columns of the overscan when computing its median
     n=8
     ncrej = 8

     if nx//binx < 4000:
         # this is an image, with ROI 3Kx3K. Images do not have prescan
         # quick-and-dirty approach to tag as images those datafiles having fewer than 4000 columns.
         nprescan = 0
     else: 
         nprescan = 50//binx

     print("binx = %d biny = %d nx=%d ny=%d nprescan = %d" % (binx,biny,nx,ny,nprescan))

     ovrscn1 = np.median(q1[n:ny-1,nx-(ncovrscn-ncrej):nx])
     ovrscn2 = np.median(q2[n:ny-1,nx-(ncovrscn-ncrej):nx])
     ovrscn3 = np.median(q3[n:ny-1,nx-(ncovrscn-ncrej):nx])
     ovrscn4 = np.median(q4[n:ny-1,nx-(ncovrscn-ncrej):nx])
     sigovrscn1 = np.std(q1[n:ny-1,nx-(ncovrscn-ncrej):nx],ddof=1)
     sigovrscn2 = np.std(q2[n:ny-1,nx-(ncovrscn-ncrej):nx],ddof=1)
     sigovrscn3 = np.std(q3[n:ny-1,nx-(ncovrscn-ncrej):nx],ddof=1)
     sigovrscn4 = np.std(q4[n:ny-1,nx-(ncovrscn-ncrej):nx],ddof=1)
     q1t = q1[:,nprescan:xtrim] - ovrscn1 
     q2t = q2[:,nprescan:xtrim] - ovrscn2
     q3t = q3[:,nprescan:xtrim] - ovrscn3
     q4t = q4[:,nprescan:xtrim] - ovrscn4
     
     # changing the mapping: 1<->3 and 2<->4
     # and flipping 1 and 3 along columns, 
     # but 2 and 4 along both rows and columns
     nq1 = np.flipud(q3t)
     nq2 = np.flipud(np.fliplr(q4t))
     nq3 = np.flipud(q1t)
     nq4 = np.flipud(np.fliplr(q2t))
     
     # combining
     xxtrim = xtrim-nprescan # minus 50 prescan columns 
     mosaic = np.zeros((ny*2,xxtrim*2))
     mosaic[:ny,:xxtrim] = nq1
     mosaic[:ny,xxtrim:] = nq2
     mosaic[ny:,:xxtrim] = nq3
     mosaic[ny:,xxtrim:] = nq4
     
     hdu = fits.PrimaryHDU()
     hdr6 = hdul[6].header
     hdr6['HISTORY'] = ('Overscan subtracted and merged by mosaic_v%s %s' % (versNum,versDate))
     hdr6['BIASQ1'] = ovrscn3
     hdr6['SIGBSQ1'] = sigovrscn3
     hdr6['BIASQ2'] = ovrscn4
     hdr6['SIGBSQ2'] = sigovrscn4
     hdr6['BIASQ3'] = ovrscn1
     hdr6['SIGBSQ3'] = sigovrscn1
     hdr6['BIASQ4'] = ovrscn2
     hdr6['SIGBSQ4'] = sigovrscn2
     hdu.header=hdr6
     hdu.data = mosaic
     fits.writeto(newimage,hdu.data,hdu.header,overwrite=True)

     #imdisp(mosaic)
     #plt.show()
     return newimage

 #--- main begins here ---


parser = argparse.ArgumentParser(description='reformat MODS image')
group = parser.add_mutually_exclusive_group()
group.add_argument('--image', type=str, dest='inImage', help = 'input image')
group.add_argument('--list', type=str, dest='inList', help = 'input list of images')
args = parser.parse_args()

if args.inImage:
   inImage = args.inImage
   print ("input image is %s" % (inImage))
   nimgs = 1

if args.inList:
   inList = args.inList
   print ("input image list is %s" % (inList))
   imglist = np.genfromtxt(inList,dtype=str)
   nimgs = len(imglist)

versNum = '11'
versDate = '2026-04-20'

for i in range(nimgs):

   if nimgs>1:
      inImage = imglist[i]

   mosaic(inImage)

