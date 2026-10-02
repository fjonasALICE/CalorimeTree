
eval "$(alienv shell-helper)"
alienv load O2Physics/latest
folder=JE_pp_AO2D_MC
outputname=JE_LHC23k4i_MBMC
# outputTreeName=0001_LHC26b9_GJMC
outputTreeName=0001_LHC23k4i_MBMC
# python3 downloadHyperloop.py --inputfilelist=inputfiles.txt --outputfolder=/home/fjonas/analysis/CalorimeTree/trainoutput/je_derived_data/${outputname} --filename=AO2D.root,AnalysisResults.root --nThreads=7

# optional, download trees directlz
# python3 downloadHyperloop.py --inputfilelist=inputfilesMBMC.txt --outputfolder=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName} --filename=AO2D.root,AnalysisResults.root --nThreads=5


# Run Gamma-Jet Tree producer task
# python3 runGammaJetTreeProducer.py --input=/home/fjonas/analysis/CalorimeTree/trainoutput/je_derived_data/${outputname}/fullInputList_AO2D.txt --output=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName} --configuration=/software/flo/CalorimeTree/tools/LocalRunConfigs/pp_2024_skimmed_jederived --nFilesPerJob=10 --partition=long

# check for broken jobs and resubmit them
# python3 findCrashedJobsAndResubmit.py --inputfolder=/home/fjonas/analysis/CalorimeTree/trainoutput/JE_PbPb_AO2D/${outputTreeName}

# hadd -f -k /home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName}/AnalysisResults_merged.root $(find /home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName} -type f -name "AnalysisResults.root")

# Run conversion to appropriate format
python3 startConversion.py --mc --input=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName} --nFilesPerJob=1

# Split into different centrality classes (skip for pp)
# python3 RunEventSorting.py --inputfiles=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName}/converted/InputFiles_GammaIsoTree_Run3.txt --output=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName}/sorted --centralities=0-10,0-30,10-30,30-50,50-90,0-100

# AO2D merger test
# o2-aod-merger --input /software/flo/CalorimeTree/LocalPbPbTestFlorian_GammaJetTree/inputfiles.txt --output AO2D_merged_GammaJetTree.root  --max-size 1

# cleanup
# Cleanup: Delete everything in outputTreeName folder except /sorted and /converted directories
# echo "Cleaning up ${outputTreeName} directory..."
# find /home/fjonas/analysis/CalorimeTree/trainoutput/JE_PbPb_AO2D/${outputTreeName} -mindepth 1 -not -path "*/sorted*" -not -path "*/converted*" -delete
# echo "Cleanup completed."


# conversion test
# outputTreeName=tempsubstructuretest
# python3 startConversion.py --local --input=/home/fjonas/analysis/CalorimeTree/trainoutput/${folder}/${outputTreeName} --nFilesPerJob=20 

