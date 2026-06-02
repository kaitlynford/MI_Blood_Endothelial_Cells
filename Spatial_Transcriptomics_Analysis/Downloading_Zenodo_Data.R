# Downloading data from Zenodo for spatial analysis
# Katie Ford
# 30 December 2025

# Summary: I had a hard time downloading packages from Zenodo manually and then uploading them to Sasquatch.
# As an alternative, I tried packages in R that could pull repositories from Zenodo directly to R. 

# I first tried the zendor package, which did not work. zen4R worked, but timeouts need to change.
# https://www.rdocumentation.org/packages/zen4R/versions/0.9/topics/download_zenodo

# First, install the package
# install.packages("zen4R")
library("zen4R")
library("tools")

# For reference, this is the repository for human tissue: https://zenodo.org/records/6580069

# I kept crashing my session, and forgot to set the working directory. I later had to copy them from a different directory.
setwd("/data/hps/assoc/private/chavkin_lab")

# This function will download packages to your current directory. If you do not increase the timeout parameter, large files will fail.
download_zenodo("10.5281/zenodo.6580069", timeout = 6000)

# Once this is completed, it will verify the integrity with md5 sum
# As I copied the files to a different directory (now they are here: chavkin_lab/data/MI_Spatial/Zenodo)
# I am going do double check that the md5 sums are correct:
setwd("/data/hps/assoc/private/chavkin_lab/data/MI_Spatial/Zenodo")
md5sum(dir())
# 10X_Visium_10X001.tar.gz          10X_Visium_10X0017.tar.gz          10X_Visium_10X0018.tar.gz 
# "2269dfcd63a632d832895e1bbfb4d080" "747bc2c58651a4bf074fbf88c4d9d609" "dbaa32a0a38ef3aec3bd19138b5d339e" 
# 10X_Visium_10X0020.tar.gz          10X_Visium_10X0025.tar.gz          10X_Visium_10X0026.tar.gz 
# "b434d0522595c5a5b920b2dc2d4c211c" "bedb80d5fa0513a2dc4d59b819b8e2d6" "adcea49427ee28eb15b6ee78d1e8461e" 
# 10X_Visium_10X0027.tar.gz           10X_Visium_10X009.tar.gz          10X_Visium_ACH0010.tar.gz 
# "25d94006ff0c1d5c87166dce83089e58" "d6d4c9c0c41aad6d2f8bef3f55af96c3" "d7232da9ebb87b48eb9ee67a8ada6c63" 
# 10X_Visium_ACH0011.tar.gz          10X_Visium_ACH0012.tar.gz          10X_Visium_ACH0013.tar.gz 
# "c373a65ecc421187c0f57843b228df83" "c84603839825fe981d22b6ce440880f3" "40ae8547c98791aa58df6f7c04bc7455" 
# 10X_Visium_ACH0014.tar.gz          10X_Visium_ACH0015.tar.gz          10X_Visium_ACH0016.tar.gz 
# "e7ed63801db1305d9033e0763790eb07" "80a3649b4b9ffc5be3f2130b7cc2a542" "1ee255acbebbd4c7a67e2a36162fce92" 
# 10X_Visium_ACH0019.tar.gz           10X_Visium_ACH002.tar.gz          10X_Visium_ACH0021.tar.gz 
# "4120b574b50bda31f3590a45272ab28b" "23aa4814f812adf71a055c815dc343b0" "4973d9e2b929761d694576301959dbf2" 
# 10X_Visium_ACH0022.tar.gz          10X_Visium_ACH0023.tar.gz          10X_Visium_ACH0024.tar.gz 
# "7f1336a366aa794ee777910163ce9b3c" "c43b57f2b095ecda97592ef7959199aa" "15777a71a8eb4d797e69fcd3f4e9a341" 
# 10X_Visium_ACH0028.tar.gz           10X_Visium_ACH003.tar.gz           10X_Visium_ACH004.tar.gz 
# "987f05f36374e8022d1b9b67c062b6fc" "c26dc875eac3d369f094891ed0767944" "11a80cbe4d46e75a0cc35a1d50cfad83" 
# 10X_Visium_ACH005.tar.gz           10X_Visium_ACH006.tar.gz           10X_Visium_ACH007.tar.gz 
# "0381de723e85e83d5338b365dfbb01ae" "eb465989ebc2a223bf222901dd476941" "1486224d79dd45bc7c3fdc4dc05ade6f" 
# 10X_Visium_ACH008.tar.gz                metadata-Visium.csv 
# "591bf5d48ed6285b4e141bbd71fbfb70" "7fafa248d180abd7ed025078fae96b4d" 

# Used the bash script "Uncompress_Files.sh" to uncompressed files



 
