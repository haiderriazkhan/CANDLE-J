(ns candle-j.data-copying
  (:require [tech.v3.tensor :as dtt]))

(defn stack->native-tensor [^ij.ImageStack imgStack]
  (let [z (.getSize imgStack)
        h (.getHeight imgStack)
        w (.getWidth imgStack)
        slices (mapv #(.getPixels imgStack %) (range 1 (inc z)))]
    (-> (dtt/->tensor slices {:datatype :float32
                                 :container-type :native-heap})
        (dtt/reshape [z h w]))))
