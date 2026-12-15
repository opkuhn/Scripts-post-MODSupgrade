#!/usr/bin/env python
# coding: utf-8

# Code to read in a list of images: science; standard; slitflats or comparison lamps;
# Overscan subtract and stitch the quadrants together using overscansub & merge
# Correct for bad pixels using an ascii bad pixel mask in MODSDB, using fixpix (modsFixPix.py)
# And finally divide by the color-normalized slitless pixel flat (created by mkpixflat_v2.py)
#
# Arguments: 
# The list of files to process. The full path name to the list should be given.
# The slitless pixel flat, again with the full path name given.
#
# Operates on one image at a time. Reads from the path given in the input file and outputs the 
# result in a subdirectory, Proc/
#
# This should be done one configuration at a time (mods1b Dual, mods1b Blue, mods2b Dual, etc)
#
#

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
   NoClobber = False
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

# modsProc - bias-correct and flat field MODS raw CCD images.
#
# Usage: modsProc [options] rawFile.fits [rawFile2.fits ...] flatField.fits
# 
# Where:
#   rawFile*.fits  raw MODS 8x3K FITS image(s) to process
#   pixFlat.fits   is a normalized pixel flat to apply to each rawFile.fits
# Output file will be named rawFile_otf.fits
#
# If N images are listed on the command line, (N-1) are raw images and N is
# the flat field.  Beware!
# 
# Options:
#   -b       fix bad pixels (see -l)
#   -l file  bad pixel list to use (requires -b)
#   -w nPix  width of the averaging region either side of the
#             bad pixel region (requires -b).  Default: 5 pixels
#   -f       force overwrite of an existing output file ('clobber')
#   --noflip do not flip a Red channel image X-axis (ignored if blue)
#   -v       print verbose debugging info during execution
#   -V       print version info and exit
# 
# Description:
#
#   Processes a raw MODS image as follows:
#
#    1. Remove even/odd overscan and trim (see modsBias.py)
#    2. Divide by the flat field.
#    3. If -b is given, fix known bad columns
#    4. If a Red channel image, flip about X to give the same
#       blue-to-red/left-to-right orientation as the blue channel.
#       can be suppressed with --noflip
#
#   Creates rawFile_otf.fits, otf = overscan, trimmed, and flattened
#
# Quadrant Layout of the MODS Science CCDs:
#
#      ++--------+--------++(NAXIS1,NAXSI2)
#      ||   Q3   |   Q4   ||
#      ++--------+--------++
#      ||   Q1   |   Q2   ||
# (1,1)++--------+--------++
# 
#   Each MODS quadrant has even 'e' and odd 'o' readout chains,
#   for a total of 8 readout channels.
#
# NOTE: This version hardwires the extraction of overscan (really
#       'prescan') from full-frame 8x3K images.  A future revision
#       will use header info on the overscan columns, once the CCD
#       control software permits use of overscan (this works using the
#       relevant FITS header cards, but is currently disabled by a
#       stubborn software bug in the CCD readout program that is
#       messing up the overscan delacing on readout).
#
# Authors:
#   Rick Pogge (pogge.1@osu.edu), based on the MDM4K version by Paul Martini
#
# Module Dependencies:
#   numpy
#   astropy.io.fits
#
# Modification History
#  2011 Sep 08: initial version for just bias subtraction 
#  2011 Sep 12: tested, adapted to run on MDM computers, work on MDM4K data
#  2011 Oct 04: adapted for MODS from original proc4k.py by Paul Martini,
#               with significant changes for MODS
#  2011 Oct 21: beta-release version [rwp/osu]
#  2012 Jan 24: minor modifications [rwp/osu]
#  2012 Mar 20: added getopt command-line parsing and various updates [rwp/osu]
#  2012 Apr 01: added bad pixel fixing and other options [rwp/osu]
#  2013 Dec 01: allow multiple raw images (version 2 start) [rwp/osu]
#  2014 Aug 24: using astropy.io.fits instead of unsupported pyfits and
#               suppressing nuisance FITS header warnings [rwp/osu]
#  2016 Jul 05: version that can handle binned images, but note that binned
#               images disables the -b option [rwp/osu]
#  2017 May 18: patch for astropy deprecation of .update() [rwp/osu]
#  2017 May 21: fixed bug Barry Rothberg found out of the box [rwp/osu]
#  2026 Oct 08: quick and dirty removal of overscan subtraction, for use with post-upgrade data [opk/lbto]





# --- main program ---

parser = argparse.ArgumentParser(description = 'process (overscan subtract, merge, correct bad pixels and flat field) all files in a list')

parser.add_argument('proclist', type=str, help = 'path/to/filename of files to process')
parser.add_argument('pixflatfile', type=str, help = 'path/to/filename of normalized slitless pixel flat')

args = parser.parse_args()

proclist = args.proclist
pixflatfile = args.pixflatfile

procfiles = np.genfromtxt((proclist),dtype=str)

outSuffix = '_otf'

# The pixflatfile is a simple FITS file with dimensions 8192//binx x 3088//biny
# Open the file and gather some header information

pixflat = fits.open(pixflatfile)

instr = pixflat[0].header["INSTRUME"]
dich = pixflat[0].header["DICHNAME"]
binx = pixflat[0].header["CCDXBIN"]
biny = pixflat[0].header["CCDYBIN"]
channel = pixflat[0].header["CHANNEL"]

pixflat_img = pixflat[0].data


#for bad pixel 


#caldir = "/Users/olga/Dropbox/MODS/Archon25/CalStats/Slitless/"
#flatlist = "slitless_mods1b_dual_1x1_20261128.list"

caldir = "/home/okuhn/modsMonitor/CalStats/Slitless/"

avgSize = 5       # Default size of the averaging region for bad columns
modsDir = os.getenv('MODS_DBDIR','./')  # Default database directory

usegain = 0

ncovrscn = 32
nprescan = 50

# In[10]:


# now loop through the list of files to process

for file in procfiles:
   # skip any file which does not match the configuration of the pixel flat and print a message
   # note that this file will have 6 extensions
   img2proc = fits.open(file)
   fileroot = os.path.basename(file)
 

   next = len(img2proc) - 1 # number of extensions
   if next == 0:
      mef = False
      print(f"This version of procimgs does not support simple FITS files, skipping...")
   elif next == 6:
      mef = True
      instr_img = img2proc[0].header["INSTRUME"]
      dich_img = img2proc[0].header["DICHNAME"]
      binx_img = img2proc[0].header["CCDXBIN"]
      biny_img = img2proc[0].header["CCDYBIN"]
      chan_img = img2proc[0].header["CHANNEL"]
      (ny,nx) = img2proc[1].data.shape
      nxtrim = nx - (ncovrscn//binx) - (nprescan//binx)              

   if mef == True:
      if instr_img == instr and dich_img == dich and binx_img == binx and biny_img == biny and chan_img == channel:

         oversubd_img = np.zeros((4,ny,nxtrim))
         mrgd_img = np.zeros((2*ny,2*nxtrim))
         fixd_img = np.zeros((2*ny,2*nxtrim))
         fltd_img = np.zeros((2*ny,2*nxtrim))

         #overscan subtract and trim each quadrant
         for i in range(4):
            imext = i+1
            oversubd_img[i] = overscansub(img2proc[imext].data,binx_img)

         #stitch together the 4 quadrants 
         mrgd_img = merge(oversubd_img[0],oversubd_img[1],oversubd_img[2],oversubd_img[3])

         #fix bad pixels (interpolate over & replace with interpolated value)
         fixd_img = fixpix(mrgd_img,2*nxtrim,2*ny,instr_img)

         #divide by color-normalized pixel flat that was input 
         fltd_img = fixd_img/pixflat_img

         #flip the entire image along rows if channel = RED
         if chan_img == "RED":
            fltd_img = np.fliplr(fltd_img)

         #write out file with HISTORY added
         outfile = fileroot + outSuffix + '.fits'
         if os.path.isfile(outfile):
            if NoClobber:
               print('\n** ERROR: Operation would overwrite existing FITS file %s' % (outfile))
               print('          Use -f to force output (\'clobber\').')
               print('          modsPixFlat aborting.\n')
               sys.exit(1)
            else:
               if Verbose:
                  print('** WARNING: Overwriting existing FITS file %s' % (outfile) )
               os.remove(outfile)


  # Open the raw FITS file and extract useful info from the FITS header
         if not os.path.exists('Proc/'):
            os.mkdir('Proc/')
         newimage = os.path.join('Proc/',outfile)

         hdu = fits.PrimaryHDU()
         hdrbase = img2proc[0].header
         hdr = hdrbase
         hdr['HISTORY'] = (f"procimg_v1.py used to overscan subtract, merge, fix bad pixels, flat field and flip along rows, if red channel")
         hdu.header = hdr
         hdu.data = fltd_img

         fits.writeto(newimage,hdu.data,hdu.header,overwrite=True)

      else: 
        print(f"The instrument configuration of {os.path.strip(file)} does not match that of the pixel flat. Skipping...")

