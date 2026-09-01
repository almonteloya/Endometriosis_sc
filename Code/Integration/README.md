
### Integration:


#### Second Filtering: 

We filtered for cells with high mitochondrial content and samples ambiguously assigned by Freemuxlet

Please see: Code/Integration/Filter_pools/


Note: We conducted an exploration using DoubletFinder; however, the cells identified as doublets were determined to be immune cells of interest, which led to the decision not to employ this method. 
Instead we used FindMarkers and filtered clusters which top markers were mitochondrial genes. 


#### Harmony integration: 

Samples were merged and intefrated via harmony. Dimensionality reduction and clustering at different resolutions was performed. We performed another round of filtering. 

Please see: Code/Integration/Harmony_integration.R

