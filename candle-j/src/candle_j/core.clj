(ns candle-j.core
  (:import [ij IJ ImageStack ImagePlus]
           [ij.process StackStatistics]
           [ij.gui GenericDialog]
           [ij.plugin Filters3D]
           [ij.io FileSaver])
  (:require [candle-j.data-copying :refer [stack->native-tensor]]
            [candle-j.noise-estimation :refer [estimate-noise]]
            [criterium.core :as criterium] 
            [tech.v3.datatype :as dtype]))

(def ^ImagePlus inputImage (IJ/openImage))
(def width (.getWidth inputImage))
(def height (.getHeight inputImage))
(def depth (.getNSlices inputImage))
(def dimensions (.getNDimensions inputImage))

(print width height depth dimensions)
(new StackStatistics inputImage)

(def filterParams (let [gd (new GenericDialog "Options")]
                    (.addMessage gd "Filter Parameters")
                    (.addNumericField gd "Smoothing Parameter" 0.1 2)
                    (.addNumericField gd "Patch radius" 2 1)
                    (.addNumericField gd "Search volume radius" 3 1)
                    (.showDialog gd)
                    (if (.wasCanceled gd) (IJ/log "User canceled dialog!")
                        {:beta          (.getNextNumber gd)
                         :patch-radius  (.getNextNumber gd)
                         :search-radius (.getNextNumber gd)})))

(print (filterParams :patch-radius))

(def medianFilteredImage (-> inputImage
                             (.getStack)
                             (Filters3D/filter (Filters3D/MEDIAN) 2 2 2)
                             (->> (new ImagePlus "Median Filtered Image"))))

(new StackStatistics medianFilteredImage)

(defn anscombe-transform [image] 
  (IJ/run image "32-bit" "")
  (IJ/run image "Add...", "value=0.375 stack")
  (IJ/run image "Square Root", "stack")
  (IJ/run image "Multiply...", "value=2 stack"))

(anscombe-transform inputImage)
(anscombe-transform medianFilteredImage)

(def inputImageStack (.getStack inputImage))
(def medianImageStack (.getStack medianFilteredImage))
(def inputImageArray (stack->native-tensor inputImageStack))
(def medianImageArray (stack->native-tensor medianImageStack))

(dtype/shape inputImageArray)

;; (criterium/quick-bench (stack->native-tensor medianImageStack))

;; (criterium/quick-bench (estimate-noise inputImageArray 6))