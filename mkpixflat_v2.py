#!/usr/bin/env python
# coding: utf-8

# Code to read in a list of pixel flats
# Combine them: filter by filter and then all (using numpy median)
# Correct for bad pixels using an ascii bad pixel mask in MODSDB, using modsFixPix.py
# Fit the lamp spectrum and divide by it using the algorithm of modsPixFlat.py

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy import stats 
from astropy.stats import sigma_clipped_stats
from datetime import datetime
import os, sys
import argparse

#get_ipython().run_line_magic('matplotlib', 'widget')


# In[2]:


# The list of images is created by:

# find_cals.py [-h] [-m MODE] [--binx BINX] [--biny BINY] [-e ENDDATE] daysback instr caltype archive
# e.g. 
# find_cals.py  -m dual 30 mods1b slitless /Volumes/repository/
# will find all mods1b dual grating pixel flats taken in the past 2 days
# and list them in files called: 
# slitless_mods1b_dual_1x1_20261128.list
#
# These files are in ~/Dropbox/MODS/Archon25/CalStats


# In[3]:


def imdisp(data,scl):

     plt.imshow(data,vmin=np.median(data)-scl*np.std(data),vmax=np.median(data)+scl*np.std(data),origin='lower')



# In[4]:


def overscansub(quad, binx):
     # input quad has naxis1 rows and naxis2 cols
     # and it has binx
     # returned osubquad has naxis1 rows and xtrim cols
     # reject the first 8//binx cols of the overscan 
     #
     ny,nx = quad.shape
     ncovrscn = 32//binx
     xtrim = nx - ncovrscn

     # subtracting the median within the 'restricted' overscan region and trimming
     # ncovrscn of overscan
     # ncrej = reject ncrej first columns of the overscan when computing its median
     n=8
     ncrej = 8
     nprescan = 50

     ovrscn = np.median(quad[n:ny-1,nx-(ncovrscn-ncrej):nx])
     prescan = np.median(quad[n:ny-1,:nprescan])
     osubquad = quad[:,nprescan:xtrim] - ovrscn
     return osubquad



# In[5]:


def merge(imext1,imext2,imext3,imext4):
    # stitches the 4 quadrants and returns a single image with dimension 2*ny and 2*nx
    # assumes that overscan has been subtracted and the quadrants have been trimmed of overscan _and_ prescan

    nrows,ncols = imext1.shape
    merged = np.zeros((nrows*2,ncols*2))

    # changing the mapping: 1<->3 and 2<->4
    # and flipping 1 and 3 along columns, 
    # but 2 and 4 along both rows and columns
    modsq1 = np.flipud(imext3)
    modsq2 = np.flipud(np.fliplr(imext4))
    modsq3 = np.flipud(imext1)
    modsq4 = np.flipud(np.fliplr(imext2))

    # merging
    merged[:nrows,:ncols] = modsq1
    merged[:nrows,ncols:] = modsq2
    merged[nrows:,:ncols] = modsq3
    merged[nrows:,ncols:] = modsq4

    return merged


# In[6]:


def sigclipcombine (imglist):
# this code suggested by google - to combine images with scaling and sigma clipping
    # frames: shape (n_frames, ny, nx)
    scales = np.nanmedian(imglist, axis=(1, 2))
    scaled = imglist / scales[:, None, None]

    mean_img, median_img, std_img = sigma_clipped_stats(
    scaled,
    sigma=3.0,
    maxiters=5,
    axis=0,
    )

    return mean_img, median_img, std_img


# In[7]:


def colornorm(origdata):

   # adding in the code from modsCCDRed/modsPixFlat.py which determines the ratios of strips along the horizontal and vertical boundaries 
   # and uses these to rescale the quadrants.
   # Working on the merged image to mimic exactly what modsPixFlat does - so as to understand it and use it as a starting point.

   # Global Defaults

   Verbose = True
   stripeWid = 10   # normalization stripe width in pixels
   stripeLen = 100  # normalization stripe length in pixels
   stripeOff = 1    # stripe standoff from border in pixels
   colorOff  = 150  # offset from top/bottom for color term extraction

   data = origdata.copy()

   # These are the starting pixels of each quadrant

   naxis2,naxis1 = data.shape 
   nxquad = naxis1//2
   nyquad = naxis2//2

   print(nxquad,nyquad)

   (xs1,ys1) = (0,0)
   (xs2,ys2) = (nxquad,0)
   (xs3,ys3) = (0,nyquad)
   (xs4,ys4) = (nxquad,nyquad)

   # These are the coordinates of the 4-corners pixels for
   # each quadrant used to compute the stripe vectors for
   # measuring the relative inter-quadrant gain levels.

   (x1,y1)=(nxquad-1,nyquad-1)
   (x2,y2)=(nxquad,  nyquad-1)
   (x3,y3)=(nxquad-1,nyquad)
   (x4,y4)=(nxquad,  nyquad)

   # Vertical Normalization Stripes

   v13 = np.mean(data[...,x1-stripeWid:x1],axis=1)
   v24 = np.mean(data[...,x2:x2+stripeWid],axis=1)
   vrat = v24/v13  # vertical stripe ratio

   plt.plot(range(len(vrat)),vrat)

   r21 = np.median(vrat[y1-stripeOff-stripeLen:y1-stripeOff])
   r43 = np.median(vrat[y3+stripeOff:y3+stripeOff+stripeLen])

   if Verbose:
     print('r21=%.5f r43=%.5f' % (r21,r43))

   # Horizontal Normalization Stripes

   h12 = np.mean(data[y1-stripeWid:y1,...],axis=0)
   h34 = np.mean(data[y3:y3+stripeWid,...],axis=0)
   hrat = h34/h12  # horizontal stripe ratio

   r31 = np.median(hrat[x1-stripeOff-stripeLen:x1-stripeOff])
   r42 = np.median(hrat[x2+stripeOff:x2+stripeOff+stripeLen])
   if Verbose:
     print('r31=%.5f r42=%.5f' % (r31,r42))

   # Quadrant scaling factors

   s1 = 1.0
   s2 = r21
   s3 = r31
   s4 = r43*r31
   norm=(s1+s2+s3+s4)/4

   s1 /= norm
   s2 /= norm
   s3 /= norm
   s4 /= norm

   if Verbose:
     print('   Quadrant Scaling Factors: s1=%.5f s2=%.5f s3=%.5f s4=%.5f' % (s1,s2,s3,s4))

   # For each quadrant, create a color term vector by computing the
   # mean along columns.

   if Verbose:
     print('Removing the color terms...')
     print('   Quadrant 1: [%d:%d,%d:%d]' % (xs1,nxquad-1,ys1,nyquad-1))

   cTerm = np.mean(data[ys1+colorOff:nyquad,xs1:nxquad],axis=0)
   cTerm += np.roll(cTerm,1)
   cTerm /= 2.0
   data[ys1:nyquad,xs1:nxquad] /= cTerm
   if Verbose:
     print('   Quadrant 2: [%d:%d,%d:%d]' % (xs2,naxis1-1,ys2,nyquad-1))

   cTerm = np.mean(data[ys2+colorOff:nyquad,xs2:naxis1],axis=0)
   cTerm += np.roll(cTerm,-1)
   cTerm /= 2.0
   data[ys2:nyquad,xs2:naxis1] /= cTerm

   if Verbose:
     print('   Quadrant 3: [%d:%d,%d:%d]' % (xs3,nxquad-1,ys3,naxis2-1))

   cTerm = np.mean(data[ys3:naxis2-colorOff,xs3:nxquad],axis=0)
   cTerm += np.roll(cTerm,1)
   cTerm /= 2.0
   data[ys3:naxis2,xs3:nxquad] /= cTerm

   if Verbose:
     print('   Quadrant 4: [%d:%d,%d:%d]' % (xs4,naxis1-1,ys4,naxis2-1))

   cTerm = np.mean(data[ys4:naxis2-colorOff,xs4:naxis1],axis=0)
   cTerm += np.roll(cTerm,-1)
   cTerm /= 2.0
   data[ys4:naxis2,xs4:naxis1] /= cTerm

   # If any color term vector pixels were 0, this produces an infinity in
   # corresponding pixels in the flat.  Set those pixels to 1.

   if np.any(data==float('inf')):
     data[data==float('inf')] = 1.0

   # Also take out 0 pixels in the flat to avoid divergent pixels when used

   if np.any(data==0.0):
     data[data==0.0] = 1.0;

   # Recompute the inter-quadrant scalings after removing the color term

   vc13 = np.mean(data[...,x1-stripeWid:x1],axis=1)
   vc24 = np.mean(data[...,x2:x2+stripeWid],axis=1)
   vcrat = vc24/vc13  # vertical stripe ratio

   rc21 = np.median(vcrat[y1-stripeOff-stripeLen:y1-stripeOff])
   rc43 = np.median(vcrat[y3+stripeOff:y3+stripeOff+stripeLen])

   if Verbose:
     print('rc21=%.5f rc43=%.5f' % (rc21,rc43))

   hc12 = np.mean(data[y1-stripeWid:y1,...],axis=0)
   hc34 = np.mean(data[y3:y3+stripeWid,...],axis=0)
   hcrat = hc34/hc12  # horizontal stripe ratio

   rc31 = np.median(hcrat[x1-stripeOff-stripeLen:x1-stripeOff])
   rc42 = np.median(hcrat[x2+stripeOff:x2+stripeOff+stripeLen])

   if Verbose:
     print('rc31=%.5f rc42=%.5f' % (rc31,rc42))

   # Post-color term quadrant scaling factors

   sc1 = 1.0
   sc2 = rc21
   sc3 = rc31
   sc4 = rc43*rc31

   norm=(sc1+sc2+sc3+sc4)/4
   sc1 /= norm
   sc2 /= norm
   sc3 /= norm
   sc4 /= norm

   if Verbose:
     print('sc1=%.5f sc2=%.5f sc3=%.5f sc4=%.5f' % (sc1,sc2,sc3,sc4))

   # Now reconcile the inter-quadrant scalings

   c1=s1/sc1
   c2=s2/sc2
   c3=s3/sc3
   c4=s4/sc4

   if Verbose:
     print('c1=%.5f c2=%.5f c3=%.5f c4=%.5f' % (c1,c2,c3,c4))

   # Now reconcile the inter-quadrant scalings

   data[ys1:nyquad,xs1:nxquad] *= c1
   data[ys2:nyquad,xs2:naxis1] *= c2
   data[ys3:naxis2,xs3:nxquad] *= c3
   data[ys4:naxis2,xs4:naxis1] *= c4

   return data 




# In[8]:


# modsFixPix - Fix bad columns on raw MODS images using a bad pixel list
#
# Usage: modsFixPix.py [options] inFile.fits outFile.fits
#
# Where:
#   inFiles.fits = FITS image file to fix
#   outFile.fits = output FITS file to create
#
# Options:
#   -V      print version info and exit
#   -v      print verbose debugging info during execution
#   -w nPix width of the averaging region either side of the
#             bad pixel region.  Default: 5 pixels
#   -l file use the custom bad pixel list in file
#             Default: the standard instrument bad pixel file
#                      in MODS_DBDIR (e.g., mods1r.bpl)
#
# Description:
#
#   Fixes bad columns on a MODS CCD image by replacing bad pixels
#   within a region with the median of 'good' pixels flanking that
#   region by +/-numAvg.  The default averaging region size is
#   +/-avgSize pixels (defined below), but may be overridden with the
#   -w flag.  The median in the flanking regions is computed and the
#   pixels replaced by 0.5*(med_left+med_right).
#
#   The default bad pixel list is created from the INSTRUME keyword in
#   the FITS header, thus mods1r.bpl or mods2b.bpl.  If the MODS_DBDIR
#   environment variable is undefined, it looks in the current working
#   directory, otherwise it looks in MODS_DBDIR if no path
#   specification is given with the filename.  A custom bad pixel list
#   file may be used with the -l option.
#
# Bad Pixel List Format:
#
#   The bad pixel list format is the same as used by iraf: a 4-column
#   ASCII text file with a space character delimiter.
#
#   For example:
#     #
#     # Bad pixel list for my CCD
#     #
#     xstart1 xend1 ystart1 yend1
#     xstart2 xend2 ystart2 yend2
#     ...
#
#   Units are unbinned pixels starting with pixel (1,1)
#
# Environment Variables:
#   MODS_DBDIR - directory path to MODS database files.  Defaults to ./
#                if undefined.
# readBadPixList(file) - read contents of a bad pixel list
#
# IRAF-format bad pixel coordinate list:
#    xbegin xend ybegin yend
#
#



def readBadPixList(file):
   F = open(file,'r')
   M = F.readlines()
   F.close()

   xs=[]
   xe=[]
   ys=[]
   ye=[]

   for line in M:
     inStr = line.strip()
     if not inStr.startswith('#'):
       bits = inStr.split()
       xs.append(float(bits[0])) 
       xe.append(float(bits[1])) 
       ys.append(float(bits[2])) 
       ye.append(float(bits[3])) 

   if len(xs) == 0:
     print('\n** ERROR: %s has no bad regions listed' % (file))
     print('          modsFixPix aborting.\n')
     sys.exit(1)

   return xs, xe, ys, ye


def fixpix(data,naxis1,naxis2,instID):

   fixdata = data.copy()
   channel = instr[-1]

   userBPL = False
   Verbose = True
   numAvg  = avgSize # default averaging size


   # If we were not given a bad pixel list on the command line, use the
   # INSTRUME keyword in the header to find the default


   if userBPL:
     pathBits = os.path.split(bplFile)
     if len(pathBits[0]) == 0:
       bplFile = os.path.join(modsDir,bplFile)
   else:
     bplFile = os.path.join(modsDir,instID.lower()+'.bpl')

   if os.path.isfile(bplFile) == 0:
     print('\n** ERROR: MODS bad pixel list file %s not found.' % (bplFile))
     print('          modsFixPix aborting.\n')
     sys.exit(1)

   if Verbose:
     print('Bad Pixel List: %s' % (bplFile))

   # Read and parse the bad pixel list

   xs, xe, ys, ye = readBadPixList(bplFile)

   if Verbose:
     print('%s contains %d bad pixel regions to fix' % (bplFile,len(xs)+1))

   # Page through the bad pixel list and fix the pixel

   for i in range(len(xs)):
     xstart = int(xs[i]-1)
     xend = int(xe[i])
     ystart = int(ys[i]-1)
     yend = int(ye[i])
     nx=xe[i]-xs[i]+1

     if Verbose:
       print('  Fixing pixels in region [%d:%d,%d:%d]' % (xs[i],xe[i],ys[i],ye[i]))

     # The 'fix' is to replace bad-column pixels by the median of
     # pixels +/-numAvg either side of the bad column(s).

     xsl=xstart-numAvg
     xel=xstart-1
     xsr=xend+1
     xer=xend+numAvg

     for y in range(ystart,yend,1):
       medLeft = np.median(fixdata[y,xsl:xel])
       medRight= np.median(fixdata[y,xsr:xer])
       corrVal = (medLeft+medRight)/2.0
       if (nx>1):
         fixdata[y,xstart:xend] = corrVal
       else:
         fixdata[y,xstart] = corrVal

   return fixdata


# In[28]:


# --- main program ---

parser = argparse.ArgumentParser(description = 'create a normalized pixel flat from a list of raw slitless pixel flats')

parser.add_argument('flatlist', type=str, help = 'list of flats')

args = parser.parse_args()

flatlist = args.flatlist


#for bad pixel 


#caldir = "/Users/olga/Dropbox/MODS/Archon25/CalStats/Slitless/"
#flatlist = "slitless_mods1b_dual_1x1_20261128.list"

caldir = "/home/okuhn/modsMonitor/CalStats/Slitless/"

avgSize = 5       # Default size of the averaging region for bad columns
modsDir = os.getenv('MODS_DBDIR','./')  # Default database directory

flats = np.genfromtxt(os.path.join(caldir,flatlist),dtype=str)


usegain = 0


# In[10]:


# now open each of the flats as

ff = [fits.open(f) for f in flats]




# In[11]:


filter = []
filenames = []
for f in ff:
     fh = f[0].header['FILTNAME']
     fname = f[0].header['FILENAME']
     if fh not in filter:
          filter.append(fh)
     if fname not in filenames:
          filenames.append(fname)


# In[12]:


print(f"{flatlist} contains flats with {len(filter)} different filters: {filter}")


# In[13]:


listbyfilt = [ [] for _ in range(len(filter))]
ncovrscn = 32
nprescan = 50
for f in ff:
   fh = f[0].header['FILTNAME']
   binx = f[0].header['CCDXBIN'] #  the lists have already been grouped by binning, so we just take the value from one image 
   instr = f[0].header['INSTRUME']
   (ny,nx) = f[1].data.shape
   #print(f"data have shape {nx} columns and {ny} rows")
   for i in range(len(filter)):
     if fh == filter[i]: 
       listbyfilt[i].append(f)

if instr == "MODS1B":
     g = [2.32,2.32,2.39,2.28]
if instr == "MODS1R":
     g = [2.58,2.56,2.54,2.59]
if instr == "MODS2B":
     g = [2.31,2.37,2.36,2.40]
if instr == "MODS2R":
     g = [2.34,2.28,2.31,2.28]
nxtrim = nx - (ncovrscn//binx) - (nprescan//binx)              


# In[14]:


for i in range(len(filter)):
     print(f"There are {len(listbyfilt[i])} files with the {filter[i]}")






# In[15]:


# combine flats in each filter group
# keeping the extensions separate
# I want to create an NDData array (nfilt,next,nfiles) = (4,2,5) 
# Then combine flats per filter per quadrant to reduce this to 4x2 data arrays 
# Finally combine the filters to produce 4 data arrays, one per quadrant

# combine all of the data on a  per-quadrant basis for each filter

# loop over filters
flatfilcomb = np.zeros((4,len(filter),ny,nxtrim))
flatfilmean = np.zeros((4,len(filter),ny,nxtrim))
flatfilmed = np.zeros((4,len(filter),ny,nxtrim))
flatfilsig = np.zeros((4,len(filter),ny,nxtrim))
ffmergedcomb = np.zeros((len(filter),2*ny,2*nxtrim))

mgd = np.zeros((len(filter),2*ny,2*nxtrim))
for i in range(len(filter)):
     # d will store data from all 4 amplifiers for each file taken through a specific filter
     d = np.zeros((4,len(listbyfilt[i]),ny,nx))
     flatfilmerged = np.zeros((len(filter),len(listbyfilt[i]),2*ny,2*nxtrim))
     oversubd = np.zeros((4,len(listbyfilt[i]),ny,nxtrim))
     #flatfilcomb = np.zeros((4,ny,nxtrim))

     for ext in range(4):
          imext = ext+1
          #d = [CCDData(ddi[imext].data,unit=u.adu) for ddi in listbyfilt[i]]

          for j in range(len(listbyfilt[i])):
             d[ext][j] = listbyfilt[i][j][imext].data      
             # overscan subtract
             oversubd[ext][j] = overscansub(d[ext][j],binx)
             #oversubd[ext][j][:nxtrim-3,nxtrim]
             if usegain:
                flatfilmerged[i][j] = merge(oversubd[0][j]*g[0],oversubd[1][j]*g[1],oversubd[2][j]*g[2],oversubd[3][j]*g[3])
             else:    
                flatfilmerged[i][j] = merge(oversubd[0][j],oversubd[1][j],oversubd[2][j],oversubd[3][j])
          ffmergedcomb[i] = np.median(flatfilmerged[i],axis=0)
          #flatfilcomb[ext][i] = np.median(oversubd[ext],axis=0)
          ## flatfilmean[ext][i], flatfilmed[ext][i], flatfilsig[ext][i] = sigclipcombine(oversubd[ext]) 
     #mgd[i] = merge(flatfilcomb[0][i],flatfilcomb[1][i],flatfilcomb[2][i],flatfilcomb[3][i]) 
flatcomb = np.median(ffmergedcomb,axis=0)


# In[16]:


#flatcomb is the combined flat: combine separately the flats in each filter, then combine the filters
#
flatcomb = np.median(ffmergedcomb,axis=0)
#fit and normalize the flat


# In[17]:


#plt.clf()
#imdisp(flatcomb,.1)
#plt.show()


# In[18]:


#plt.clf()
#for i in range(4):
#   plt.plot(range(nxtrim),np.mean(oversubd[i][1][ny-3:ny-1,:],axis=0),'b')
#   plt.plot(range(nxtrim),np.mean(oversubd[i][1][1:3,:],axis=0),'r')
#plt.show()


# In[19]:


""" 
diagnostic print statements 

data = flatcomb
stripeWid=10
x1=nxtrim-1
x2=nxtrim

v13 = np.mean(data[...,x1-stripeWid:x1],axis=1)
v24 = np.mean(data[...,x2:x2+stripeWid],axis=1)
vrat = v24/v13  # vertical stripe ratio

print(f"x1={x1} x2={x2} stripeWid={stripeWid} v13={v13} v24={v24}")


"""

# In[20]:

"""
more diagnostics...

plt.clf()
print(len(v13))
print(len(v24))
plt.plot(range(len(v13)),v13,'b')
plt.plot(range(len(v24)),v24,'r')
plt.show()

"""

# In[21]:


print(f"Fixing bad pixels using bpm for {instr} and naxis1,naxis2 = {2*nxtrim},{2*ny}")
flatfix = fixpix(flatcomb,2*nxtrim,2*ny,instr)


# In[22]:


print(f"Color-normalizing the combined flat that has been corrected for bad pixels.")
flatnorm = colornorm(flatfix)


# In[23]:


#plt.clf()
#imdisp(flatnorm,1)
#plt.show()


# In[25]:


#write normalized pixel flat into a new *fits file:
# use one of the input file headers as the basis
# add history telling which files were combined
# and the program used to create the flat
# 
outfile = flatlist[:flatlist.find("list")] + "pixflat.fits"

newimage = os.path.join(caldir,outfile)

hdu = fits.PrimaryHDU()

hdrbase = (ff[0][0]).header

hdr = hdrbase
hdr['HISTORY'] = (f"mkpixflat_v2 used {len(filenames)} files to create this pixelflat")
hdr['HISTORY'] = (f"Files: {filenames}")

hdu.header = hdr
hdu.data = flatnorm

fits.writeto(newimage,hdu.data,hdu.header,overwrite=True)

